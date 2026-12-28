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

if __package__:
    from .path_plan import PathPlan
    from .bond_plan import BondPlan
else:
    from path_plan import PathPlan
    from bond_plan import BondPlan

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
    namespace = dict(vars(module),
                     _z_mag=_PinMagnitude, _project_factors=_project_factors,
                     _contract_small=_contract_small)
    # Preserve the prototype's compiler flags, including future annotations.
    tree.body = [node for node in tree.body if isinstance(node, ast.ImportFrom)
                 and node.module == "__future__"] + [top]
    exec(compile(tree, module.__file__, "exec"), namespace)
    return namespace["top16_direct"]


wid, bind = load_snapshot()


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


def _single_layer(gates, start):
    """Return a signed numerator lookup when each output has at most one path."""
    fixed, sign, mixed = start, 1, 0
    suffix = []
    for op, qs, _ in gates:
        if op in ("id", "barrier"):
            continue
        if op == "h":
            bit = 1 << qs[0]
            if suffix or mixed & bit:
                return None
            mixed |= bit
            continue
        if op not in ("x", "cx", "ccx", "z", "cz", "ccz"):
            return None
        phase = op.endswith("z")
        mask = sum(1 << q for q in (qs if phase else qs[:-1]))
        target = 0 if phase else 1 << qs[-1]
        if mixed:
            suffix.append((mask, target))
        elif fixed & mask == mask:
            fixed ^= target
            if phase:
                sign = -sign

    suffix.reverse()  # Each signed gate is its own inverse.
    def lookup(x):
        value = sign
        for mask, target in suffix:
            if x & mask == mask:
                x ^= target
                if not target:
                    value = -value
        if (x ^ fixed) & ~mixed:
            return 0
        return -value if (x & fixed & mixed).bit_count() % 2 else value

    return lookup, mixed.bit_count()


def _exact_path(z, power):
    """Convert a + b√2 + i(c + d√2) to the inspector's eighth-root basis."""
    a, b, c, d = z.a, z.b, z.c, z.d
    common = abs(a) | abs(b) | abs(c) | abs(d)
    if not common:
        return dict(numerator="0", power=0)
    shift = (common & -common).bit_length() - 1
    a, b, c, d = a >> shift, b >> shift, c >> shift, d >> shift
    power -= 2 * shift
    if not (a & 1 or c & 1):
        a, b, c, d = b, a // 2, d, c // 2
        power -= 1
    if not (b or c or d):
        return dict(numerator=str(a), power=power)
    return dict(coefficients=list(map(str, (a, b + d, c, d - b))), power=power)


def _path_value(z, denom, power):
    """Round only after summation. Rationalize near-cancelling surds."""
    root = Decimal(2).sqrt()

    def surd(a, b):
        if a * b < 0:
            return Decimal(a*a - 2*b*b) / (a - root*b)
        return a + root*b if b else Decimal(a)

    scale = surd(denom.a, denom.b) * (Decimal(2) ** power)
    factor = scale.sqrt()
    real, imag = surd(z.a, z.b), surd(z.c, z.d)
    amp = wid._DecimalAmplitude(real / factor if real else Decimal(0),
                                imag / factor if imag else Decimal(0))
    return amp, (real*real + imag*imag) / scale if z else Decimal(0)


class Reader:
    def __init__(self, source, start=0, wrapper=None, raw=False, progress=None, bond_kernel=None):
        self.n, self.gates = wid._parse(source)
        self.start = int(start)
        if self.start < 0 or self.start.bit_length() > self.n:
            raise ValueError(f"Expected an unsigned {self.n}-bit input")
        self.cache = {}
        self.wrapper = wrapper
        self.width = wrapper["width"] if wrapper else self.n
        self.raw = raw
        self.single = self.path = None
        if raw:
            self.evaluate, self._candidates = bind(self.ring.read())
        else:
            self.reduced = _cancel_inverses(self.n, self.gates)
            self.single = _single_layer(self.reduced, self.start)
            if not self.single:
                args = wid, self.n, self.reduced, self.start, progress
                self.path = BondPlan.prepare(*args, bond_kernel) or PathPlan(*args)

    @cached_property
    def ring(self):
        # Direct addresses need neither an expanded ring schedule nor the
        # Walsh polynomial. Retain the original ordering for raw reads.
        depth, swaps, schedule = wid._layers(self.n, self.gates)
        return wid.LayeredRing(depth, swaps, wid._polynomial(self.n, schedule, self.start))

    @cached_property
    def candidates(self):
        # Only the no-address CLI needs to choose addresses. Candidate
        # selection never supplies an amplitude to a fixed-address query.
        if self.raw:
            return self._candidates()
        if self.single and self.single[1] <= 14:
            sparse = _sparse_signed(self.reduced, self.start)
            if sparse is not None:
                state, _ = sparse
                return tuple(sorted(state, key=lambda x: (-abs(state[x]), x))[:16])
        return bind(self.ring.read())[1]()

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
                diagnostics = dict(pins=0, forced=0, conflicts=0, changes=[])
                if self.raw:
                    with redirect_stdout(io.StringIO()) as log:
                        amp = self.evaluate(x)
                    diagnostics = dict(pins=sum(line.startswith("pin ") for line in log.getvalue().splitlines()),
                                       raw=True)
                    probability = amp.real * amp.real + amp.imag * amp.imag
                elif isinstance(self.path, BondPlan):
                    amp = self.path.read(x)
                    probability = amp.real * amp.real + amp.imag * amp.imag
                    diagnostics["path"] = dict(hidden=self.path.hidden, width=self.path.width,
                                               cuts=self.path.cuts, blocks=len(self.path.leaves))
                else:
                    if self.path:
                        z = self.path.read(x)
                        denom, power = self.path.denom, self.path.power
                        diagnostics["path"] = dict(hidden=self.path.hidden, width=self.path.width,
                                                   cuts=self.path.cuts, quadratic=len(self.path.quadratic))
                    else:
                        lookup, power = self.single
                        z, denom = wid._Z(lookup(x)), wid._ONE
                        diagnostics["path"] = dict(hidden=0, width=0)
                    if self.single or self.path.exact:
                        diagnostics["exact"] = _exact_path(z, power)
                    amp, probability = _path_value(z, denom, power)

                def format_row(precision):
                    return (str(x), f"{x:0{self.n}b}", f"{amp.real:.{precision}g}{amp.imag:+.{precision}g}i",
                            f"{probability:.{precision}g}")

                self.cache[x] = dict(parts=[str(amp.real), str(amp.imag)],
                                     short=format_row(10), full=format_row(17), **diagnostics)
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

            if not self.raw:
                stats["path"] = dict(wrapped=True)
            return dict(short=format_row(10), full=format_row(17), raw=self.raw, **stats)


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
            method = "Prototype estimate" if args.raw else "Full path sum"
            print(*record["full"], record["pins"], record.get("forced", ""),
                  len(record.get("changes", [])) if not args.raw else "", method, sep="\t", flush=True)


if __name__ == "__main__":
    main()
