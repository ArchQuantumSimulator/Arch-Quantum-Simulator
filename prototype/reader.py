"""Fixed-address interface to the original WidV7 prototype (stdlib only)."""
import argparse
import ast
import hashlib
import io
import json
import sys
import types
from contextlib import redirect_stdout
from functools import cached_property
from itertools import groupby
from math import ldexp
from pathlib import Path
from time import monotonic

if __package__:
    from .pin_plan import FeedbackPlan, PinPlan, UnsupportedPlan, _walsh
else:
    from pin_plan import FeedbackPlan, PinPlan, UnsupportedPlan, _walsh

# When imported from the repository root, V6's numbers.py shadows the
# standard library module used by decimal.
if "numbers" not in sys.modules and Path("numbers.py").is_file():
    import sysconfig
    sys.path.insert(0, sysconfig.get_path("stdlib"))
    try:
        import numbers
    finally:
        sys.path.pop(0)
from decimal import Decimal, localcontext, MIN_EMIN, MAX_EMAX

SNAPSHOT = "a2d4cabe6925ace8c514116a58aa722e151f8573bc1c7f76cc0f85b7e2ac6521"


def load_snapshot():
    path = Path(__file__).with_name("widv7.py")
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != SNAPSHOT:
        raise RuntimeError("The WidV7 prototype differs from the archived snapshot.")
    module = types.ModuleType("arch_widv7_prototype")
    module.__file__ = str(path)
    sys.modules[module.__name__] = module
    tree = ast.parse(source, str(path))
    exec(compile(tree, str(path), "exec"), vars(module))
    return module, _reader_factory(module, tree)


class _PinNorm(Decimal):
    """Keep products in Decimal range, including eval_word's 1e-7 tolerance."""

    def __rmul__(self, other):
        return Decimal(other) * Decimal(self)


class _SquaredNorm:
    """Sum p + q√2 exactly. Scale just once when multiplying each bucket."""

    __slots__ = ("p", "q")

    def __init__(self, p, q):
        self.p, self.q = p, q

    def __add__(self, other):
        return _SquaredNorm(self.p + other.p, self.q + other.q)

    def __radd__(self, start):
        return self if start == 0 else NotImplemented

    def __rmul__(self, product):
        mantissa, shift = wid._scaled(self.p, self.q)
        return _PinNorm(Decimal(product) * (Decimal(mantissa) * (Decimal(2) ** shift)))


class _PinMagnitude:
    """Compare sign preferences and compute pin norms without unscaled floats."""

    __slots__ = ("p", "q")

    def __init__(self, z):
        # |z|² = p + q√2 in the snapshot's integer ring.
        self.p = z.a*z.a + 2*z.b*z.b + z.c*z.c + 2*z.d*z.d
        self.q = 2*(z.a*z.b + z.c*z.d)

    def __gt__(self, other):
        # top16_direct compares |s0 - s1| with |s0 + s1| before eval_word.
        # Compare the difference of their squares to zero, including ties.
        p, q = self.p - other.p, self.q - other.q
        if p * q >= 0:
            return p > 0 or q > 0
        return (p*p > 2*q*q) if p > 0 else (2*q*q > p*p)

    def __pow__(self, exponent):
        if exponent != 2:
            return NotImplemented
        return _SquaredNorm(self.p, self.q)


def _project_factors(decoded):
    """Convert only the optional Python candidate search to scaled complex values."""
    buckets = []
    for terms in decoded:
        signed = {}
        for z, mask in terms:
            wid._put(signed, mask & ~1, -z if mask & 1 else z)
        parts = [(wid._scaled(z.a, z.b), wid._scaled(z.c, z.d), mask)
                 for mask, z in signed.items()]
        # Every word contains one value from each factor. A common power
        # of two per factor preserves the ranking and the relative phases.
        shift = max((e for re, im, _ in parts for m, e in (re, im) if m), default=0)
        bucket = {}
        for (r, er), (i, ei), mask in parts:
            value = complex(ldexp(r, er - shift), ldexp(i, ei - shift))
            if value:
                bucket[mask] = value
        if bucket:
            buckets.append(bucket)
    return buckets


class _BucketIndex:
    """Track factor membership in insertion order, indexed by sign position."""

    def __init__(self, hidden):
        self.hidden = hidden
        self.factors = {}
        self.members = {}
        self.sizes = {}
        self.serial = 0

    def add(self, factor):
        self.serial += 1
        self.factors[self.serial] = factor
        for bit in wid._bits(wid._scope(factor) & self.hidden):
            key = bit.bit_length()
            self.members.setdefault(key, {})[self.serial] = factor
            self.sizes[key] = self.sizes.get(key, 0) + len(factor)

    def cost(self, bit):
        key = bit.bit_length()
        return len(self.members.get(key, ())), self.sizes.get(key, 0), key

    def remove(self, bit):
        selected = self.members.pop(bit.bit_length(), {})
        for slot, factor in selected.items():
            del self.factors[slot]
            for other in wid._bits(wid._scope(factor) & self.hidden & ~bit):
                key = other.bit_length()
                del self.members[key][slot]
                self.sizes[key] -= len(factor)
        return list(selected.values())


def _contract_small(raw_decoded, u_ref_count):
    """Same ascending signs and 512-term limit as top16_direct's initial pass."""
    index = _BucketIndex(wid._scope(u_ref_count))
    for terms in raw_decoded:
        factor = {}
        for value, mask in terms:
            wid._put(factor, mask, value)
        index.add(factor)
    count = 0
    for bit in sorted(u_ref_count):
        group = index.members.get(bit.bit_length())
        if not group:
            continue
        size = 1
        for factor in group.values():
            size *= len(factor)
            if size > 512:
                break
        else:
            product = {0: wid._ONE}
            for factor in index.remove(bit):
                product = wid._product(product, factor)
            summed = {m: v * 2 for m, v in product.items() if not m & bit}
            if summed:
                index.add(summed)
            count += 1
    return [[(v, m) for m, v in d.items()] for d in index.factors.values()], count


def _reader_factory(module, tree):
    """Expose the verified snapshot's eval_word and defer its independent search.

    top16_direct combines setup, float ranking, and evaluation. Arch already
    has its addresses. Split the pinned function at its named assignments
    so only the no-address Python CLI runs ranking. Keep the archived pin policy
    for raw reads. Only the hash-checked source enters this compiler.
    """
    top = next(f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name == "top16_direct")
    body = top.body
    at = {node.targets[0].id: i for i, node in enumerate(body)
          if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)}
    # Move the projection and the trailing all-ones fallback into a closure.
    search, result = ast.parse("""
def candidates_for_poly():
    proj_buckets = _project_factors(decoded)
    return tuple(candidates)
return eval_word, candidates_for_poly
""").body
    ast.increment_lineno(search, body[at["vis_mask"]].lineno - 1)
    ast.copy_location(result, body[at["rows"]])
    fallback = at["factor_u_masks"] - 1
    search.body[1:1] = body[at["all_proj_u"]:at["u_base"]] + [body[fallback]]
    setup = ast.parse("decoded, contracted_u_count = _contract_small(raw_decoded, u_ref_count)").body
    top.body = (body[:at["active_dicts"]] + setup + body[at["decoded"] + 1:at["vis_mask"] + 1]
                + body[at["u_base"]:fallback]
                + body[at["factor_u_masks"]:at["rows"]] + [search, result])
    # Let checked readers request a cut before building a large product,
    # including two-factor buckets that the archived policy never pins.
    event, = (node for node in ast.walk(top) if isinstance(node, ast.If)
              and ast.unparse(node.test) == "est_terms > 262144 and len(with_u) > 2")
    extra = ast.parse("_expensive_product(est_terms, with_u)", mode="eval").body
    event.test = ast.copy_location(ast.BoolOp(ast.Or(), [event.test, extra]), event.test)
    ast.fix_missing_locations(event)
    namespace = dict(vars(module), _expensive_product=lambda size, group: False,
                     _z_mag=_PinMagnitude, _project_factors=_project_factors,
                     _contract_small=_contract_small)
    # Preserve the prototype's compiler flags, including future annotations.
    tree.body = [node for node in tree.body if isinstance(node, ast.ImportFrom)
                 and node.module == "__future__"] + [top]
    exec(compile(tree, module.__file__, "exec"), namespace)
    return namespace["top16_direct"]


wid, bind = load_snapshot()


def forced_negative(factor, bit):
    """Return the only viable sign of u, or None if both are possible.

    In F = A + u B the restriction F(+1) vanishes iff A = -B, and
    F(-1) vanishes iff A = B. Check one pair first to cheaply rule out
    most factors. Confirm the full identity in the prototype's integer
    coefficient ring. A small floating-point magnitude is never a proof.
    """
    mask, value = next(iter(factor.items()))
    other = factor.get(mask ^ bit)
    if other == value:
        negative = False
    elif other == -value:
        negative = True
    else:
        return None
    if not wid._fix(factor, bit, 0, not negative):
        return negative
    return None


def _dense_product(left, right, bit, report):
    """Use XOR convolution only when many products share each output mask."""
    # Table indices are coordinates in the span of the two supports. A
    # high wire number alone must never increase the allocation.
    limit = min(16384, len(left) * len(right) // 16)
    basis = {}
    for factor in (left, right):
        for mask in factor:
            while mask:
                pivot = mask.bit_length()
                if pivot not in basis:
                    basis[pivot] = mask
                    if 1 << len(basis) > limit:
                        return None
                    break
                mask ^= basis[pivot]
    masks = [0]
    for row in basis.values():
        masks += [mask ^ row for mask in masks]
    a = [left.get(m, wid._ZERO) for m in masks]
    b = [right.get(m, wid._ZERO) for m in masks]
    _walsh(a)
    _walsh(b)
    for i in range(len(a)):
        if report and i % 16 == 0:
            report(i, len(a))
        a[i] = a[i] * b[i]
    del b
    _walsh(a)
    # H² = 2^rank I. Division here is exact for all four integer components.
    rank = len(basis)
    return {m: wid._Z(v.a >> rank, v.b >> rank, v.c >> rank, v.d >> rank)
            for m, v in zip(masks, a) if not m & bit and v}


def _even_product(left, right, bit, report=None):
    """Compute exactly the terms that survive summation over this sign."""
    if len(left) < len(right):
        left, right = right, left
    if len(right) >= 16 and len(left) * len(right) >= 4096:
        # Transform overhead is worthwhile for large integer coefficients.
        if any(max(v.a.bit_length(), v.b.bit_length(), v.c.bit_length(), v.d.bit_length()) >= 2048
               for v in (next(iter(left.values())), next(iter(right.values())))):
            dense = _dense_product(left, right, bit, report)
            if dense is not None:
                return dense
    halves = ([], [])
    for mask, value in right.items():
        halves[bool(mask & bit)].append((mask, value))
    result = {}
    for i, (a, u) in enumerate(left.items()):
        if report and i % 8 == 0:
            report(i, len(left))
        # Opposite parities give an odd term, which eval_word discards.
        for b, v in halves[bool(a & bit)]:
            mask = a ^ b
            value = u * v
            if mask in result:
                value = result[mask] + value
            if value:
                result[mask] = value
            else:
                result.pop(mask, None)
    return result


class _Solved(Exception):
    """Leave eval_word before it discards a branch or applies norm correction."""


def _cut_branches(path):
    """List the live assignments to a short prefix of eval_word's pin events."""
    choices = [0]
    for bit, negative, forced in path:
        # The prototype followed choices[0]. Its proof that the opposite
        # sign vanishes applies only under that specific earlier assignment.
        preferred = bit if negative else 0
        choices = ([m | preferred for m in choices] +
                   [m | (preferred ^ bit) for m in choices[int(forced):]])
    return choices


class BrowserSolver:
    """Send the source polynomial once. Never round masks via JS Number."""

    def __init__(self, solve):
        self.solve = solve
        self.source = None

    def __call__(self, poly, x, cut):
        payload = ""
        if self.source is not poly:
            payload = json.dumps([poly.n, poly.hidden, poly.power,
                                  [[(c, hex(m)) for c, m in f] for f in poly.factors]])
            self.source = poly
        result = self.solve(payload, str(x), cut["index"], cut["preferred"], cut["branches"] == 1)
        if result:
            return wid._DecimalAmplitude(*map(Decimal, json.loads(result)))


def _expensive_product(size, group):
    """Estimate coefficient work before multiplying a checked bucket."""
    if len(group) < 2 or size <= 256:
        return False
    # A single coefficient samples each factor without scanning its table.
    # Give small integers more room, but also bound two-factor products.
    bits = 1
    for factor in group:
        z = next(iter(factor.values()))
        bits = max(bits, z.a.bit_length(), z.b.bit_length(), z.c.bit_length(), z.d.bit_length())
    return size * bits > 1 << 18


class PinGuard:
    """Supply checked signs to the snapshot's eval_word, local to one reader."""

    max_cuts = 3  # At most eight assignments, with a shared work budget.

    def __init__(self, evaluate, n, progress=None, solver=None):
        self.n = n
        code = evaluate.__code__
        cells = dict(zip(code.co_freevars, evaluate.__closure__))
        self.progress = progress
        self.original = evaluate
        self.poly = cells["poly"].cell_contents
        self.solver = solver
        self.feedback = None
        self.rejected = set()
        self.total = sum(len(bits) for bits, _ in cells["components"].cell_contents)
        self.remaining = self.index = None
        self.base = cells["u_base"].cell_contents
        self.signs = cells["u_base"] = types.CellType(self.base)
        self.components = {}
        cells["comp_cache"] = types.CellType(self.components)
        # Only eval_word sees these hooks. The original module and function
        # remain usable, including by another reader in this interpreter.
        namespace = dict(evaluate.__globals__, _expensive_product=_expensive_product,
                         _take_bucket=self.take, _product=self.product, print=self.pin)
        self.evaluate = types.FunctionType(code, namespace, closure=tuple(cells.values()))
        try:
            self.plan = PinPlan(evaluate, wid, _BucketIndex, progress)
        except UnsupportedPlan:
            self.plan = None

    def take(self, remaining, buckets):
        # eval_word starts a new set per component. It only appends to the
        # returned rest list, so the surviving factors need no rescanning.
        if remaining is not self.remaining:
            self.remaining = remaining
            self.index = _BucketIndex(wid._scope(remaining))
        index = self.index
        for factor in buckets[len(index.factors):]:
            index.add(factor)
        # Match _take_bucket(sorted(remaining), buckets) on both wasm32 and desktop.
        bit = self.bit = min(remaining, key=index.cost)
        self.bucket = index.remove(bit)
        self.done += 1
        self.report()
        return bit, self.bucket, list(index.factors.values())

    def report(self, *product):
        if self.progress and monotonic() >= self.next_update:
            self.progress(self.done - 1, self.total, self.pins, *product)
            self.next_update = monotonic() + 0.25

    def product(self, left, right):
        if len(left) == 1 and left.get(0) == wid._ONE:
            return right
        if right is self.bucket[-1]:
            report = self.report if self.progress and len(left) * len(right) >= 4096 else None
            return _even_product(left, right, self.bit, report)
        return wid._product(left, right)

    def pin(self, event, bit, size, count):
        # The snapshot emits this event immediately before reading u_base.
        if event != "pin" or count != len(self.bucket):
            raise RuntimeError("Unexpected prototype pin event")
        self.pins += 1
        forced = {sign for factor in self.bucket
                  if (sign := forced_negative(factor, bit)) is not None}
        if self.pins <= self.max_cuts and len(forced) < 2:
            negative = next(iter(forced), bool(self.base & bit))
            self.path.append((bit, negative, bool(forced)))
            result = self.solve(self.x)
            if result is not None:
                raise _Solved(result)
        if len(forced) != 1:
            # Two opposite requirements kill both branches. Let eval_word
            # report the zero. With no requirement keep its preferred sign.
            if forced:
                self.conflicts += 1
            return
        self.forced += 1
        negative = forced.pop()
        if negative != bool(self.base & bit):
            self.changes.append([bit.bit_length() - self.n - 2, -1 if negative else 1])
            self.signs.cell_contents = self.base ^ bit

    def solve(self, x):
        """Retry from the unpinned factors, never from a normalized estimate."""
        indices = [b.bit_length() - self.n - 2 for b, _, _ in self.path]
        choices = _cut_branches(self.path)
        cut = dict(index=indices[0], indices=indices, preferred=-1 if self.path[0][1] else 1,
                   branches=len(choices), hidden=self.poly.hidden)
        if self.solver and len(indices) == 1:
            value = self.solver(self.poly, x, cut)
            if value is not None:
                cut["solver"] = "equation"
                return value, dict(pins=0, forced=0, conflicts=0, changes=[], feedback=cut)
        mask = wid._scope(b for b, _, _ in self.path)
        if mask in self.rejected:
            return None
        try:
            if self.feedback is None or self.feedback.mask != mask:
                self.feedback = FeedbackPlan(self.original, wid, mask, self.progress)
        except UnsupportedPlan:
            self.rejected.add(mask)
            return None
        value = self.feedback.read(x, choices)
        cut["solver"] = "python"
        return value, dict(pins=0, forced=0, conflicts=0, changes=[], feedback=cut)

    def read(self, x):
        self.x = x
        self.path = []
        if self.plan is not None:
            for bit, pivot, _, _ in self.plan.stages:
                if pivot:
                    continue
                self.path.append((bit, bool(self.plan.fixed & bit), False))
                result = self.solve(x)
                if result is not None:
                    return result
                if len(self.path) == self.max_cuts:
                    break
            try:
                return self.plan.read(x)
            except UnsupportedPlan:
                # A projection may vanish for this particular address.
                # Let the original evaluator resolve any forced signs.
                self.path = []
        self.signs.cell_contents = self.base
        self.next_update = self.done = 0
        self.pins = self.forced = self.conflicts = 0
        self.changes = []
        try:
            value = self.evaluate(x)
            return value, dict(pins=self.pins, forced=self.forced, conflicts=self.conflicts,
                               changes=self.changes)
        except _Solved as solved:
            return solved.args[0]
        finally:
            self.bucket = self.remaining = self.index = None
            # A cache hit would omit the earlier sign decisions from this
            # address's diagnostics. Reader caches complete annotated rows.
            self.components.clear()


def _cancel_inverses(n, gates):
    """Cancel only exact adjoints adjacent on every shared wire, as in widv7.js."""
    adjoint = {"s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t", "sx": "sxdg", "sxdg": "sx"}
    symmetric = {"cz", "ccz", "swap", "rzz", "cp", "cu1"}

    def opposite(a, b):
        if a is None:
            return b is None
        a, b = ("".join(s.split()).removeprefix("+") for s in (a, b))
        return (a[1:] if a.startswith("-") else "-" + a) == b

    stacks = [[] for _ in range(n)]
    removed = set()
    for i, (op, qs, angle) in enumerate(gates):
        if op in ("id", "barrier"):
            continue
        if stacks[qs[0]]:
            j = stacks[qs[0]][-1]
            prev, wires, theta = gates[j]
            if (prev == adjoint.get(op, op) and (wires == qs or op in symmetric)
                    and all(stacks[q] and stacks[q][-1] == j for q in qs) and opposite(angle, theta)):
                for q in qs:
                    stacks[q].pop()
                removed.update((j, i))
                continue
        for q in qs:
            stacks[q].append(i)
    return [g for i, g in enumerate(gates) if i not in removed] if removed else gates


def _defer_h(gates):
    """Move H through RX/RZ by exchanging their axes, flushing before other gates."""
    pending, out = set(), []
    for op, wires, angle in gates:
        if op == "h":
            pending.symmetric_difference_update(wires)
        elif op in ("rx", "rz") and wires[0] in pending:
            out.append(("rz" if op == "rx" else "rx", wires, angle))
        else:
            for q in wires:
                if q in pending:
                    out.append(("h", (q,), None))
                    pending.remove(q)
            out.append((op, wires, angle))
    out.extend(("h", (q,), None) for q in sorted(pending))
    return out


def _sparse_signed(gates, start, max_states=16384, max_work=1 << 25):
    """Exact signed numerators for small live supports, including large work registers."""
    ops = [(op, qs) for op, qs, _ in gates if op not in ("barrier", "id")]
    if any(op not in ("h", "x", "cx", "ccx", "z", "cz", "ccz") for op, _ in ops):
        return None
    state, power = {start: 1}, 0
    for mixing, group in groupby(ops, key=lambda gate: gate[0] == "h"):
        if not mixing:
            # A signed permutation never merges addresses. Target 0 means
            # a phase flip conditioned on all operands, including the last.
            flips = [(sum(1 << q for q in qs), 0) if op.endswith("z") else
                     (sum(1 << q for q in qs[:-1]), 1 << qs[-1]) for op, qs in group]
            max_work -= len(state) * len(flips)
            if max_work < 0:
                return None
            out = {}
            for x, a in state.items():
                for mask, target in flips:
                    if x & mask == mask:
                        if target:
                            x ^= target
                        else:
                            a = -a
                out[x] = a
            state = out
            continue
        for _, (q,) in group:
            max_work -= 2 * len(state)
            if max_work < 0:
                return None
            bit = 1 << q
            out = {}
            for x, a in state.items():
                low, high = x & ~bit, x | bit
                out[low] = out.get(low, 0) + a
                out[high] = out.get(high, 0) + (-a if x & bit else a)
            state = {x: a for x, a in out.items() if a}
            if len(state) > max_states:
                return None
            power += 1
    return state, power


class Reader:
    def __init__(self, source, start=0, wrapper=None, raw=False, progress=None, solver=None):
        self.ring = wid.compile_qasm(source, int(start))
        poly = self.ring.read()
        self.n = poly.n
        self.guard = None
        self.sparse = None
        if not raw and not wrapper:
            n, gates = wid._parse(source)
            reduced = _cancel_inverses(n, gates)
            if reduced is not gates or any(op in ("ccx", "ccz") for op, _, _ in gates):
                self.sparse = _sparse_signed(reduced, int(start))
            if self.sparse is None and reduced is not gates:
                folded = wid._polynomial(n, wid._layers(n, _defer_h(reduced))[2], int(start))
                if folded.hidden < poly.hidden:
                    poly = folded
        if self.sparse is None:
            self.evaluate, self._candidates = bind(poly)
            if not raw:
                self.guard = PinGuard(self.evaluate, self.n, progress, solver)
        self.cache = {}
        self.wrapper = wrapper
        self.width = wrapper["width"] if wrapper else self.n

    @cached_property
    def candidates(self):
        if self.sparse is not None:
            state, _ = self.sparse
            return tuple(sorted(state, key=lambda x: (-abs(state[x]), x))[:16])
        return self._candidates()

    def read(self, address):
        x = int(address)
        if x < 0 or x.bit_length() > self.width:
            raise ValueError(f"Expected an unsigned {self.width}-bit address")
        if self.wrapper:
            return self._wrapped(x)
        return self._direct(x)

    def _direct(self, x):
        if x not in self.cache:
            with localcontext() as ctx:
                ctx.Emin, ctx.Emax = MIN_EMIN, MAX_EMAX
                if self.sparse is not None:
                    state, power = self.sparse
                    num = state.get(x, 0)
                    if num:
                        shift = (num & -num).bit_length() - 1
                        num >>= shift
                        power -= 2 * shift
                    else:
                        power = 0
                    scale = Decimal(2) ** power
                    amp = Decimal(num) / scale.sqrt()
                    probability = Decimal(num*num) / scale
                    diagnostics = dict(pins=0, forced=0, conflicts=0, changes=[],
                                       exact=dict(numerator=str(num), power=power))
                elif self.guard:
                    amp, diagnostics = self.guard.read(x)
                else:
                    with redirect_stdout(io.StringIO()) as log:
                        amp = self.evaluate(x)
                    diagnostics = dict(pins=sum(line.startswith("pin ") for line in log.getvalue().splitlines()),
                                       raw=True)
                if self.sparse is None:
                    probability = amp.real * amp.real + amp.imag * amp.imag
                row = [(probability, x, amp)]
                self.cache[x] = dict(
                    parts=[str(amp.real), str(amp.imag)],
                    short=next(wid._amplitude_rows(self.ring, row, 10)),
                    full=next(wid._amplitude_rows(self.ring, row, 17)),
                    **diagnostics,
                )
        return self.cache[x]


    def _wrapped(self, x):
        """Only for Arch exports whose full gate sequence was verified by Arch."""
        target = int(self.wrapper["marked"])
        stats = dict(pins=0, forced=0, conflicts=0, changes=[])
        if x.bit_length() <= self.n:
            selected = self._direct(target)
            row = self._direct(x)
            for result in ([row] if target == x else [row, selected]):
                for key in ("pins", "forced", "conflicts"):
                    stats[key] += result.get(key, 0)
                stats["changes"].extend(result.get("changes", []))
        with localcontext() as ctx:
            ctx.prec = 40
            ctx.Emin, ctx.Emax = MIN_EMIN, MAX_EMAX
            if x.bit_length() > self.n:
                # All scratch is uncomputed at the end of an export.
                real = imag = Decimal(0)
            else:
                a, b = map(Decimal, selected["parts"])
                t = 2 - 4 * (a*a + b*b)
                lo, hi = Decimal(0), Decimal(1)
                for _ in range(self.wrapper["iterations"]):
                    lo, hi = hi, t*hi - lo
                gain = hi + lo if x == target else hi - lo
                real, imag = (Decimal(v)*gain or Decimal(0) for v in row["parts"])

            def format_row(precision):
                return [str(x), f"{x:0{self.width}b}", f"{real:.{precision}g}{imag:+.{precision}g}i",
                        f"{real*real+imag*imag:.{precision}g}"]

            return dict(short=format_row(10), full=format_row(17), raw=self.guard is None, **stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qasm", help="flat OpenQASM file or - for stdin")
    parser.add_argument("addresses", nargs="*", help="decimal output addresses in query order")
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--json", action="store_true", help="emit one JSON record per address")
    parser.add_argument("--raw", action="store_true", help="retain the archived pin choices and tie order")
    parser.add_argument("--wrapper", type=json.loads, help=argparse.SUPPRESS)
    args = parser.parse_args()
    source = sys.stdin.read() if args.qasm == "-" else Path(args.qasm).read_text(encoding="utf8")
    reader = Reader(source, args.start, args.wrapper, args.raw)
    if not args.json:
        print("Address\tBasis state\tAmplitude\tProbability\tPin events\tForced signs\tCorrected signs\tMethod")
    for word in args.addresses or reader.candidates:
        record = reader.read(word)
        if args.json:
            print(json.dumps(record), flush=True)
        else:
            method = ("Exact sparse simulation" if "exact" in record else
                      "Full contraction" if "feedback" in record else "Prototype estimate")
            print(*record["full"], record["pins"], record.get("forced", ""),
                  len(record.get("changes", [])) if not args.raw else "", method, sep="\t", flush=True)


if __name__ == "__main__":
    main()
