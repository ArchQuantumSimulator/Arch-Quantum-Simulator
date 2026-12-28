"""Contract repeated numerical two-wire interactions at their wire boundaries.

Within a block, keep the snapshot's integer weights and normalization, including
all intermediate Hadamard signs. Only the contractions between blocks use
complex doubles. No rounding of angles to ideal gates, or branch selection.
"""
from array import array
from collections import Counter
from decimal import Decimal
from functools import lru_cache
import json
from time import monotonic

if __package__:
    from .path_plan import PathPlan
    from .pin_plan import _Table, _join, _spread
else:
    from path_plan import PathPlan
    from pin_plan import _Table, _join, _spread


def _blocks(n, gates):
    """Group operations while neither wire has interacted with a third wire."""
    last = [None] * n
    pending = [[] for _ in last]
    blocks = []
    for gate in gates:
        op, qs, _ = gate
        if op in ("barrier", "id"):
            continue
        if len(qs) == 1:
            pending[qs[0]].append(gate)
            continue
        a, b = qs
        if last[a] is None or last[a] != last[b]:
            last[a] = last[b] = len(blocks)
            blocks.append((tuple(sorted(qs)), []))
        ops = blocks[last[a]][1]
        for q in qs:
            ops.extend(pending[q])
            pending[q].clear()
        ops.append(gate)
    for q, tail in enumerate(pending):
        if last[q] is None:
            blocks.append(((q,), tail))
        else:
            blocks[last[q]][1].extend(tail)
    return blocks


@lru_cache(maxsize=128)
def _primitive(wid, size, gate):
    """The original path weights of a primitive, indexed by output then input."""
    columns = [PathPlan(wid, size, [gate], x) for x in range(1 << size)]
    # A primitive has no internal sums and a common scale for every column.
    rows = [[(i, z) for i, col in enumerate(columns) if (z := col.read(y))]
            for y in range(1 << size)]
    return rows, columns[0].denom, columns[0].power


@lru_cache(maxsize=256)
def _matrix(wid, size, gates):
    dim = 1 << size
    rows = [[wid._ONE if i == j else wid._ZERO for i in range(dim)] for j in range(dim)]
    scale, power = wid._ONE, 0
    for gate in gates:
        matrix, norm, exponent = _primitive(wid, size, gate)
        scale *= norm
        power += exponent
        rows = [[sum((z * rows[k][j] for k, z in terms), wid._ZERO) for j in range(dim)]
                for terms in matrix]
    # Flatten with inputs in the low bits. In particular, keep the small
    # non-swap entries of RXX(theta) RYY(theta) when theta is close to pi/2.
    values = (wid._z_to_complex(z, scale, power) for row in rows for z in row)
    return tuple(complex(float(v.real), float(v.imag)) for v in values)


def _sweep(masks, order):
    """Move a block locally when that lowers the cost of a spatial sweep.

    Prefix XOR gives the open legs. Crossing a block exchanges two adjacent
    contractions, so their work difference can be updated incrementally.
    """
    n = len(order)
    prefix = [0]
    for i in order:
        prefix.append(prefix[-1] ^ masks[i])

    def cost(a, b):
        return 1 << (a | b).bit_count()

    for _ in range(5):
        changed = False
        for i in range(n):
            v = masks[order[i]]
            best, dest = 0, i
            for stride in (-1, 1):
                delta = 0
                for d in range(1, 13):
                    j = i + d * stride
                    if not 0 <= j < n:
                        break
                    a, b = prefix[j], prefix[j+1]
                    w = masks[order[j]]
                    delta += cost(a ^ v, w) - cost(a, w) + stride * (cost(b, v) - cost(a, v))
                    if delta < best:
                        best, dest = delta, j
            if dest != i:
                order.insert(dest, order.pop(i))
                for k in range(min(i, dest), max(i, dest)):
                    prefix[k+1] = prefix[k] ^ masks[order[k]]
                changed = True
        if not changed:
            break
    return prefix


def _tree(masks, order, window=6):
    """Plan small contiguous groups, then choose where two sweeps meet."""
    boundary = _sweep(masks, order)
    n = len(order)
    costs = {(i, i+1): 0 for i in range(n)}
    splits = {}

    def choose(a, b, positions):
        outer = boundary[a] ^ boundary[b]
        costs[a, b], splits[a, b] = min(
            (costs[a, k] + costs[k, b] + (1 << (outer | (boundary[k] ^ boundary[a])).bit_count()), k)
            for k in positions)

    for length in range(2, min(window, n) + 1):
        for a in range(n - length + 1):
            choose(a, a + length, range(a+1, a+length))
    for length in range(window+1, n):
        choose(0, length, range(length-window, length))
        choose(n-length, n, range(n-length+1, n-length+window+1))
    if n > window:
        choose(0, n, range(1, n))

    path, roots = [], {}
    # Children precede parents in the order the subproblems were solved.
    todo = [(0, n)]
    while todo:
        a, b = todo.pop()
        if b == a+1:
            roots[a, b] = order[a]
            continue
        k = splits[a, b]
        if (a, k) not in roots:
            todo.extend([(a, b), (k, b), (a, k)])
            continue
        roots[a, b] = n + len(path)
        path.append((roots[a, k], roots[k, b]))
    return costs[0, n], path


def _layout(wires):
    # A leg joins consecutive uses of the same wire. Missing input/output
    # legs are fixed by the requested ket/bra and never enter the sum.
    legs = [[0] * (2*len(qs)) for qs in wires]
    last, edge = {}, 1
    for i, qs in enumerate(wires):
        for j, q in enumerate(qs):
            if q in last:
                k, p = last[q]
                legs[k][p] = legs[i][j] = edge
                edge <<= 1
            last[q] = i, j + len(qs)
    masks = list(map(sum, legs))
    # The most frequent non-unit stride identifies columns of a row-major grid.
    strides = Counter(qs[1]-qs[0] for qs in wires if len(qs) == 2 and qs[1]-qs[0] > 1)
    keys = [lambda i: sum(wires[i])]
    if strides:
        stride = strides.most_common(1)[0][0]
        keys.append(lambda i: (sum(q % stride for q in wires[i]),
                               -sum(q // stride for q in wires[i])))
    _, path = min(_tree(masks, sorted(range(len(wires)), key=key)) for key in keys)
    return legs, masks, path


def _slices(masks, path, width):
    """Restrict large boundaries by enumerating shared legs in the outer sum."""
    scopes = masks.copy()
    for a, b in path:
        scopes.append(scopes[a] ^ scopes[b])
    cuts = []
    while True:
        widest = max(scopes, key=int.bit_count)
        if widest.bit_count() <= width:
            return cuts
        # Prefer a leg whose removal also reduces other expensive joins.
        bits = []
        while widest:
            bit = widest & -widest
            bits.append(bit)
            widest ^= bit
        bit = max(bits, key=lambda b: sum(1 << s.bit_count() for s in scopes if b & s))
        cuts.append(bit)
        scopes = [s & ~bit for s in scopes]


def _indices(left, right):
    """Put shared axes first in both operands, then their unshared axes."""
    shared = [q for q in left if q in right]
    a = [q for q in left if q not in shared]
    b = [q for q in right if q not in shared]
    perms = [[1 << axes.index(q) for q in shared + rest]
             for axes, rest in ((left, a), (right, b))]
    return a + b, (len(shared), *perms)


def _contract(a, b, spec):
    """Sum over shared legs. Two- and four-term dots dominate grid sweeps."""
    shared, pa, pb = spec
    size = 1 << shared
    ia, ib = _spread(pa[:shared]), _spread(pb[:shared])
    rows, cols = _spread(pa[shared:]), _spread(pb[shared:])
    out = []
    for y in cols:
        v = [b[y | k] for k in ib]
        if size == 4:
            p, q, r, s = v
            _, j, k, l = ia
            out.extend([a[x]*p + a[x|j]*q + a[x|k]*r + a[x|l]*s for x in rows])
        elif size == 2:
            p, q = v
            j = ia[1]
            out.extend([a[x]*p + a[x|j]*q for x in rows])
        else:
            for x in rows:
                total = 0j
                for j, z in zip(ia, v):
                    total += a[x | j]*z
                out.append(total)
    return out


class BondPlan:
    """Numerical full path sum on a graph of one- and two-wire matrices."""

    @classmethod
    def prepare(cls, wid, n, gates, start, progress, kernel):
        # Preserve the algebraic path for symbolic circuits. Look for a
        # repeated interaction in a rotated basis, irrespective of angles.
        if (any(len(qs) > 2 for _, qs, _ in gates) or
                not any(a and "pi" not in a and Decimal(a) for _, _, a in gates)):
            return None
        blocks = _blocks(n, gates)
        if not any(sum(len(qs) == 2 for _, qs, _ in ops) >= 2 and
                   any(op == "h" for op, _, _ in ops) for _, ops in blocks):
            return None
        return cls(wid, n, blocks, start, progress, kernel)

    def __init__(self, wid, n, blocks, start, progress=None, kernel=None, max_width=19):
        self.kernel, self.progress = kernel, progress
        self.leaves, self.steps = [], []
        self.previous = None
        legs, masks, path = _layout([wires for wires, _ in blocks])
        self.blocks, self.legs, self.start = blocks, legs, start
        cuts = _slices(masks, path, max_width)
        sliced = {e: 1 << (n+j) for j, e in enumerate(cuts)}
        self.n, self.cuts = n, len(cuts)
        self.hidden = sum(mask.bit_count() for mask in masks) // 2
        nodes = []
        for (wires, gates), axes in zip(blocks, legs):
            ops = tuple((op, tuple(wires.index(q) for q in qs), angle) for op, qs, angle in gates)
            weights = _matrix(wid, len(wires), ops)
            base, external, free, columns = 0, [], [], []
            for j, (q, edge) in enumerate(zip(wires + wires, axes)):
                if edge in sliced:
                    external.append((sliced[edge], 1 << j))
                elif edge:
                    free.append(edge)
                    columns.append(1 << j)
                elif j < len(wires):
                    base |= ((start >> q) & 1) << j
                else:
                    external.append((1 << q, 1 << j))
            table = _Table(free, sum(mask for mask, _ in external))
            self.leaves.append((table, external, [base | k for k in _spread(columns)], weights))
            nodes.append(table)
        self.width = 0
        for i, j in path:
            a, b = nodes[i], nodes[j]
            if len(a) < len(b):
                a, b = b, a
            rows, spec = _indices(a.rows, b.rows)
            out = _join(rows, [a, b])
            self.width = max(self.width, len(rows))
            self.steps.append((a, b, out, json.dumps(spec) if kernel else spec))
            nodes.append(out)
        self.output = nodes[-1]
        self.output.keep = True

    def equation(self):
        """One equation for the inspector, with the output bits left open."""
        terms, definitions = [], []
        for i, ((wires, gates), axes) in enumerate(zip(self.blocks, self.legs)):
            def bits(edges, output):
                return ", ".join(f"s[{edge.bit_length()-1}]" if edge else
                                 f"x[{q}]" if output else str((self.start >> q) & 1)
                                 for q, edge in zip(wires, edges))

            inputs = bits(axes[:len(wires)], False)
            outputs = bits(axes[len(wires):], True)
            terms.append(f"B{i}[{outputs} | {inputs}]")
            names = ", ".join(f"q[{q}]" for q in wires)
            ops = [op + (f"({angle})" if angle else "") + " " + ", ".join(f"q[{q}]" for q in qs)
                   for op, qs, angle in gates]
            definitions.append(f"B{i} on ({names})\n  " + ("; ".join(ops) or "identity"))
        sigma = f"Σ over s in {{0,1}}^{self.hidden} " if self.hidden else ""
        return (f"A(x) = {sigma}(\n  " + " ×\n  ".join(terms) +
                "\n)\n\nEach B lists output bits | input bits in the given wire order. "
                "Apply gates from left to right.\n\n" + "\n".join(definitions))

    def read(self, x):
        result = 0j
        next_update = 0
        for part in range(1 << self.cuts):
            key = x | ((part ^ (part >> 1)) << self.n)
            changed = -1 if self.previous is None else key ^ self.previous
            self.previous = None
            for t, external, indices, weights in self.leaves:
                if changed < 0 or changed & t.visible:
                    fixed = sum(k for bit, k in external if key & bit)
                    values = [weights[i | fixed] for i in indices]
                    t.values = (array("d", (v for z in values for v in (z.real, z.imag)))
                                if self.kernel else values)
            for k, (a, b, out, spec) in enumerate(self.steps):
                if self.progress and monotonic() >= next_update:
                    self.progress(k, len(self.steps), str(part+1), self.cuts, "bonds")
                    next_update = monotonic() + 0.25
                if changed < 0 or changed & out.visible:
                    if self.kernel:
                        out.values = array("d", [0.0]) * (2 * len(out))
                        self.kernel(a.consume(), b.consume(), out.values, spec)
                    else:
                        out.values = _contract(a.consume(), b.consume(), spec)
            result += complex(*self.output.values) if self.kernel else self.output.values[0]
            self.previous = key
        return result
