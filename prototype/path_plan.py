"""Fixed-boundary contraction of the logical gates of a routed circuit.

Both ring schedulers restore the placement. Use the logical wires here to
avoid expanding routing trips and three-wire gates into extra path variables.
A SWAP in the source still exchanges wires, including in physical QASM.
"""
from decimal import Decimal
from functools import lru_cache
from heapq import heappop, heappush
from time import monotonic

if __package__:
    from .pin_plan import _Table, _join, _spread, _sum_branch
else:
    from pin_plan import _Table, _join, _spread, _sum_branch


class _Network:
    """Bit references are twice a variable index plus a complement bit.

    Index zero is fixed to zero. Each mixing gate makes one new variable.
    Keep controlled flips reversible until the output bits have been bound.
    """

    def __init__(self, wid, n, gates, start):
        self.wid = wid
        self.wires = [(start >> q) & 1 for q in range(n)]
        self.count = self.power = 0
        self.factors, self.flips, self.norms = [], [], []
        self.rotations = {}
        self.exact = True
        for op, qs, angle in gates:
            if op not in ("barrier", "id"):
                self.gate(op, qs, angle)

    def fresh(self):
        self.count += 1
        return self.count << 1

    def flip(self, q, a, b=1):
        if not a or not b:
            return
        if a == b == 1:
            self.wires[q] ^= 1
            return
        old = self.wires[q]
        new = self.wires[q] = self.fresh()
        self.flips.append((old, a, b, new))

    def rotation(self, op, angle):
        # Use the snapshot's integer representation of the specified direction.
        # CRZ needs the half-angle pair so its inactive branch has the same norm.
        # A rounded direction can look like a unit for very small radians.
        # Only label symbolic angles and literal zero as exact.
        if "pi" not in angle and Decimal(angle):
            self.exact = False
        if op == "crz":
            angle = f"({angle})/2"
        if angle not in self.rotations:
            p, q = self.wid._rotation(angle)
            self.rotations[angle] = p, q, p*p + q*q
        p, q, norm = self.rotations[angle]
        squared = op in ("p", "u1", "cp", "cu1", "crz")
        if norm.b == 0 and norm.a in (1, 2):
            self.power += (norm.a - 1) * (2 if squared else 1)
        else:
            self.norms.append(norm * norm if squared else norm)
        iq = self.wid._I * q
        if op == "rx":
            return p, -iq, -iq, p
        if op == "ry":
            return p, -q, q, p
        lo, hi = p - iq, p + iq
        if op == "rz":
            return lo, hi
        if op == "rzz":
            return lo, hi, hi, lo
        if op == "crz":
            return norm, lo * lo, norm, hi * hi
        if op in ("p", "u1"):
            return norm, hi * hi
        if op in ("cp", "cu1"):
            return norm, norm, norm, hi * hi
        raise ValueError(f"Unsupported path gate {op!r}")

    def gate(self, op, qs, angle):
        w = self.wires
        q = qs[0]
        a = w[q]
        one, i = self.wid._ONE, self.wid._I
        if op == "swap":
            w[q], w[qs[1]] = w[qs[1]], a
            return
        if op == "cswap":
            _, b, c = qs
            if a == 1:
                w[b], w[c] = w[c], w[b]
            elif a:
                self.flip(b, w[c])
                self.flip(c, a, w[b])
                self.flip(b, w[c])
            return
        if op in ("x", "y"):
            if op == "y":
                self.factors.append(((a,), (i, -i)))
            w[q] ^= 1
            return
        if op in ("cx", "cy", "ccx"):
            if op == "cy":
                self.factors.append(((a, w[qs[1]]), (one, i, one, -i)))
            self.flip(qs[-1], a, w[qs[1]] if op == "ccx" else 1)
            return

        # The first reference is the low table bit. For a mixing gate
        # the input is bit zero and the output is bit one.
        refs = tuple(w[j] for j in qs)
        if op in ("h", "rx", "ry", "sx", "sxdg"):
            w[q] = self.fresh()
            refs += (w[q],)
        if op == "h":
            self.power += 1
            weights = one, one, one, -one
        elif op in ("sx", "sxdg"):
            self.power += 2
            z = i if op == "sx" else -i
            weights = one + z, one - z, one - z, one + z
        elif op in ("z", "cz", "ccz"):
            weights = (one,) * ((1 << len(qs)) - 1) + (-one,)
        elif op in ("s", "sdg"):
            weights = one, i if op == "s" else -i
        elif op in ("t", "tdg"):
            self.power += 1
            weights = self.wid._Z(b=1), one + i if op == "t" else one - i
        elif angle is not None:
            weights = self.rotation(op, angle)
        else:
            raise ValueError(f"Unsupported path gate {op!r}")
        self.factors.append((refs, weights))


def _index(values, refs):
    return sum(((values[r >> 1] ^ r) & 1) << j for j, r in enumerate(refs))


def _components(leaves):
    """Separate independent sums before choosing any slice variables."""
    groups = {}
    for leaf in leaves:
        for bit in leaf[0].rows:
            groups.setdefault(bit, []).append(leaf)
    while groups:
        todo = [next(iter(groups))]
        component = {}
        while todo:
            for leaf in groups.pop(todo.pop(), ()):
                table = leaf[0]
                if table not in component:
                    component[table] = leaf
                    todo.extend(table.rows)
        yield list(component.values())


class _Quadratic:
    """Sum phases i^L (-1)^Q by binary Gauss elimination.

    Output bits can change the signs of linear terms but never the graph.
    Compile its elimination once and replay just those signs per query.
    """

    def __init__(self, wid, leaves, phases, fixed):
        self.cut_refs = tuple(fixed.values())
        edges, sources = {}, []
        odd = negative = 0
        for (table, refs, weights, columns), phase in zip(leaves, phases):
            if phase is None:
                # All variables of this factor are fixed in each slice.
                sources.append((refs, weights, [0] * len(weights)))
                continue
            cross = (phase[3] - phase[1] - phase[2]) % 4 if len(refs) == 2 else 0
            signs = [0] * len(weights)
            for bit, col in zip(table.rows, columns):
                if bit in fixed:
                    continue
                edges.setdefault(bit, 0)
                # Adding two odd linear coefficients carries into the sign.
                if phase[col] & 1:
                    negative ^= odd & bit
                    odd ^= bit
                for j, p in enumerate(phase):
                    if (phase[j ^ col] - p) & 2:
                        signs[j] |= bit
            if cross and len(table.rows) == 2 and not any(u in fixed for u in table):
                a, b = table.rows
                edges[a] ^= b
                edges[b] ^= a
            sources.append((refs, weights, signs))
        self.size = len(edges)
        self.wid, self.sources, self.negative = wid, sources, negative
        self.turns, self.pairs = [], []
        self.isolated = 0
        # 1 + i^c (-1)^L = (1+i^c) i^(-c L), c odd, L a parity.
        # Expanding the parity modulo four toggles its entire clique.
        while odd:
            v = odd & -odd
            ns = edges.pop(v)
            self.turns.append((v, ns, ns & ~odd))
            odd ^= ns | v
            for u in wid._bits(ns):
                edges[u] ^= (ns ^ u) | v
        # Only signs remain. Summing a connected pair gives 2 (-1)^(L K).
        while edges:
            v, ns = edges.popitem()
            if not ns:
                self.isolated |= v
                continue
            u = ns & -ns
            left, right = ns ^ u, edges.pop(u) ^ v
            self.pairs.append((v, u, left, right))
            for bit in wid._bits(left):
                edges[bit] ^= (right & ~bit) | v
            for bit in wid._bits(right):
                edges[bit] ^= (left & ~bit) | u
        self.power = -2 * (len(self.pairs) + self.isolated.bit_count())

    def read(self, values, report):
        if not self.cut_refs:
            return self._sum(values)
        result = self.wid._ZERO
        for j in range(1 << len(self.cut_refs)):
            if report:
                report(0, self.size, j, len(self.cut_refs))
            for k, ref in enumerate(self.cut_refs):
                values[ref] = (j >> k) & 1
            result += self._sum(values)
        return result

    def _sum(self, values):
        signs = self.negative
        factors = []
        for refs, weights, high in self.sources:
            i = _index(values, refs)
            signs ^= high[i]
            if weights[i] != self.wid._ONE:
                factors.append(weights[i])
        one, i = self.wid._ONE, self.wid._I
        for v, ns, carry in self.turns:
            minus = signs & v
            factors.append(one - i if minus else one + i)
            signs ^= carry ^ (ns if minus else 0)
        negate = False
        for v, u, left, right in self.pairs:
            if signs & v:
                negate ^= bool(signs & u)
                signs ^= right
            if signs & u:
                signs ^= left
            signs ^= left & right
        if signs & self.isolated:
            return self.wid._ZERO
        z = self.wid._multiply_scales(factors)
        return -z if negate else z


def _min_fill(leaves, width):
    """Maintain elimination costs locally, including on disconnected circuits."""
    neighbors = {}
    order, cuts, work = [], [], 0
    for t, *_ in leaves:
        for u in t:
            neighbors.setdefault(u, set()).update(v for v in t if v != u)
    queue, costs = [], {}

    def update(u):
        ns = neighbors[u]
        # A wide variable can become eligible as its neighbors disappear.
        if len(ns) > width:
            costs.pop(u, None)
            return
        missing = sum(len(ns - neighbors[q]) - 1 for q in ns)
        cost = missing, len(ns), u
        if costs.get(u) != cost:
            costs[u] = cost
            heappush(queue, cost)

    for u in neighbors:
        update(u)
    while neighbors:
        while queue:
            entry = heappop(queue)
            u = entry[-1]
            if costs.get(u) == entry:
                break
        else:
            # Bind a highly connected bit explicitly and sum BOTH values.
            # Its neighbors need no fill edges when it is held fixed.
            u = max(neighbors, key=lambda v: len(neighbors[v]))
            cuts.append(u)
            for v in neighbors.pop(u):
                neighbors[v].remove(u)
                update(v)
            continue
        order.append(u)
        del costs[u]
        ns = neighbors.pop(u)
        work += 1 << len(ns)
        changed = ns.copy()
        for v in ns:
            neighbors[v].remove(u)
        # A new edge changes both endpoints and the fill count of each
        # common neighbor. All other live costs stay valid.
        for v in ns:
            for w in ns - neighbors[v] - {v}:
                changed.update(neighbors[v] & neighbors[w])
                neighbors[v].add(w)
                neighbors[w].add(v)
        for v in changed:
            update(v)
    return order, cuts, work


class _Tables:
    """Bound table width, never the number of terms included in the sum."""

    def __init__(self, wid, n, leaves, order, cuts):
        self.wid, self.n = wid, n
        self.steps, self.scalars, self.leaves = [], [], []
        self.previous = None
        positions = {bit: j for j, bit in enumerate(cuts)}
        self.cut_refs = [None] * len(cuts)
        groups = {u: {} for u in order}

        def add(t):
            if not t.rows:
                t.keep = True
                self.scalars.append(t)
            for u in t:
                groups[u][t] = None

        for table, refs, weights, columns in leaves:
            rows, local = [], []
            for u, column in zip(table.rows, columns):
                if u in positions:
                    k = positions[u]
                    self.cut_refs[k] = refs[column.bit_length() - 1] >> 1
                    table.visible |= 1 << (n + k)
                else:
                    rows.append(u)
                    local.append(column)
            table.rows = rows
            self.leaves.append((table, refs, weights, _spread(local)))
            add(table)
        for u in order:
            inputs = list(groups.pop(u))
            other = sorted({v for t in inputs for v in t if v != u})
            for t in inputs:
                for v in t:
                    if v != u:
                        del groups[v][t]
            dest = _join(other, inputs)
            add(dest)
            self.steps.append((u, inputs, dest))
        self.width = max((len(t.rows) for _, _, t in self.steps), default=0)

    def read(self, values, x, report):
        # Gray order changes just one sliced bit per step. Tables independent
        # of the change remain valid, including across consecutive addresses.
        total = 1 << len(self.cut_refs)
        result = self.wid._ZERO
        for j in range(total):
            gray = j ^ (j >> 1)
            key = x | (gray << self.n)
            changed = -1 if self.previous is None else key ^ self.previous
            self.previous = None
            for k, ref in enumerate(self.cut_refs):
                values[ref] = (gray >> k) & 1
            for table, refs, weights, offsets in self.leaves:
                if changed < 0 or table.visible & changed:
                    index = _index(values, refs)
                    table.values = [weights[index ^ k] for k in offsets]
            for k, (bit, inputs, dest) in enumerate(self.steps):
                if report and k % 32 == 0:
                    report(k, len(self.steps), j, len(self.cut_refs))
                if changed < 0 or dest.visible & changed:
                    _sum_branch(bit, inputs, dest)
            self.previous = key
            result += self.wid._multiply_scales([t.values[0] for t in self.scalars])
        return result


@lru_cache(maxsize=64)
def _phase(wid, weights):
    """Recognize a quadratic phase table up to a common complex scale."""
    z = weights[0]
    if len(weights) > 4 or not z:
        return None
    iz = wid._I * z
    turns = {z: 0, iz: 1, -z: 2, -iz: 3}
    if not all(w in turns for w in weights):
        return None
    phase = [turns[w] for w in weights]
    if len(phase) == 4 and (phase[3] - phase[1] - phase[2]) & 1:
        return None
    return phase


def _component_plan(wid, n, leaves, width):
    # Conditioning all inputs to non-quadratic weights leaves a Gauss sum.
    # Compare its slice count with the work for local table elimination.
    phases, fixed = [], {}
    for table, refs, weights, columns in leaves:
        phase = _phase(wid, weights)
        phases.append(phase)
        if phase is None:
            for bit, col in zip(table, columns):
                fixed[bit] = refs[col.bit_length() - 1] >> 1
    if fixed:
        order, cuts, work = _min_fill(leaves, width)
        if (len(leaves) << len(fixed)) >= (work << len(cuts)):
            return _Tables(wid, n, leaves, order, cuts)
    return _Quadratic(wid, leaves, phases, fixed)


class PathPlan:
    """Bind both boundaries, then sum only the unresolved internal bits."""

    def __init__(self, wid, n, gates, start, progress=None, *, max_width=12):
        net = _Network(wid, n, gates, start)
        self.wid, self.progress = wid, progress
        self.power = net.power
        self.denom = wid._multiply_scales(net.norms)
        self.exact = net.exact and self.denom == wid._ONE
        # A dependency is an output mask, or None for an internal bit.
        deps = [0] + [None] * net.count
        self.fixed = self.mask = 0
        self.outputs, self.inverse = [], []
        for q, ref in enumerate(net.wires):
            if ref < 2:
                self.mask |= 1 << q
                self.fixed |= ref << q
            else:
                deps[ref >> 1] = 1 << q
                self.outputs.append((q, ref))

        # Undo a controlled flip directly if its output and controls are
        # known. Otherwise insert H H = I at its output. The exact kernel
        # δ(new, old XOR ab) = ½ Σ_r (-1)^(r·new + r·old + r·ab)
        # exposes the intervening bit r without changing the readout basis.
        # For CX each term is quadratic, even in a dense routed circuit.
        one = wid._ONE
        cz = (one, one, one, -one)
        ccz = (one,) * 7 + (-one,)
        for old, a, b, new in reversed(net.flips):
            da, db, dn = deps[a >> 1], deps[b >> 1], deps[new >> 1]
            if None in (da, db, dn):
                r = net.fresh()
                deps.append(None)
                self.power += 2
                net.factors.extend([((r, new), cz), ((r, old), cz)])
                if a == 1 or b == 1:
                    net.factors.append(((r, b if a == 1 else a), cz))
                else:
                    net.factors.append(((r, a, b), ccz))
            else:
                if old >= 2:
                    deps[old >> 1] = da | db | dn
                self.inverse.append((old, a, b, new))

        self.values = [0] * len(deps)
        leaves, self.scalars = [], []
        hidden = {}
        for refs, weights in net.factors:
            visible, rows, columns = 0, [], []
            for j, ref in enumerate(refs):
                dep = deps[ref >> 1]
                if dep is None:
                    rows.append(hidden.setdefault(ref >> 1, 1 << len(hidden)))
                    columns.append(1 << j)
                else:
                    visible |= dep
            if rows:
                leaves.append((_Table(rows, visible), refs, weights, columns))
            else:
                self.scalars.append((refs, weights))
        self.hidden = len(hidden)
        self.quadratic, self.tables = [], []
        self.width = self.cuts = 0
        for group in _components(leaves):
            plan = _component_plan(wid, n, group, max_width)
            self.cuts = max(self.cuts, len(plan.cut_refs))
            if isinstance(plan, _Quadratic):
                self.quadratic.append(plan)
                self.power += plan.power
            else:
                self.tables.append(plan)
                self.width = max(self.width, plan.width)

    def report(self, done, total, part, cuts):
        if monotonic() >= self.next_update:
            self.progress(done, total, str(part + 1), cuts)
            self.next_update = monotonic() + 0.25

    def read(self, x):
        if x & self.mask != self.fixed:
            return self.wid._ZERO
        values = self.values
        for q, ref in self.outputs:
            values[ref >> 1] = ((x >> q) ^ ref) & 1
        for old, a, b, new in self.inverse:
            bit = values[new >> 1] ^ ((values[a >> 1] ^ a) & (values[b >> 1] ^ b) & 1)
            if old < 2:
                if bit != old:
                    return self.wid._ZERO
            else:
                values[old >> 1] = bit ^ (old & 1)

        factors = [weights[_index(values, refs)] for refs, weights in self.scalars]
        self.next_update = 0
        for phase in self.quadratic:
            factors.append(phase.read(values, self.report if self.progress else None))
        if not all(factors):
            return self.wid._ZERO
        for plan in self.tables:
            z = plan.read(values, x, self.report if self.progress else None)
            if not z:
                return z
            factors.append(z)
        return self.wid._multiply_scales(factors)
