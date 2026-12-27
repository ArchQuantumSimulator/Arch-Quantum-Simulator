"""Wid V7 — a standalone, uncontracted signed Walsh polynomial.

Run `python widv7.py` for the desktop editor (PyQt5) or
`python widv7.py circuit.qasm` to print the expression. In Python, build
it once and read the result without formatting it.

    >>> ring = compile_qasm("qreg q[2]; h q[0]; cx q[0],q[1];")
    >>> polynomial = ring.read()
    >>> polynomial is ring.read()
    True
    >>> print(polynomial)
    A(z) = 2^(-3/2) (1+z[0]*z[1])
    >>> compile_qasm("qubit q; h q; t q; h q;").read().hidden
    1

Each factor is a sum of (symbolic coefficient, sign mask) terms. Bit 0
negates a term, bits 1..n select physical output signs z[q] = (-1)^x[q],
and the remaining bits select hidden signs u[j]. The amplitude polynomial
is the product of the factors divided by sqrt(2)^power, formally summed
over the hidden signs. The positions view reads the first 16 factors in
storage order. The amplitudes view and --top16 show estimates from
top16_direct. It scores nearby basis addresses at one hidden assignment,
so the candidate list need not contain the global peaks.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from math import atan2, cos, sin, pi, ldexp, sqrt, log
from pathlib import Path
import re
import sys

# Let decimal import the standard library's numbers module beside V6's numbers.py.
if "numbers" not in sys.modules and Path(__file__).with_name("numbers.py").is_file():
    import sysconfig
    sys.path.insert(0, sysconfig.get_path("stdlib"))
    try:
        import numbers
    finally:
        sys.path.pop(0)

from decimal import Decimal, MAX_EMAX, MIN_EMIN, localcontext


@dataclass(frozen=True, slots=True)
class OutputPolynomial:
    n: int
    hidden: int
    power: int
    factors: tuple[tuple[tuple[str, int], ...], ...]

    def first16(self):
        """Read stored positions 1 through 16, or the available prefix."""
        return self.factors[:16]

    def format_factor(self, factor):
        def term(coefficient, mask):
            parts = [] if coefficient == "1" else [coefficient]
            signs = mask >> 1
            while signs:
                bit = signs & -signs
                j = bit.bit_length() - 1
                parts.append(f"z[{j}]" if j < self.n else f"u[{j-self.n}]")
                signs ^= bit
            return ("-" if mask & 1 else "+") + ("*".join(parts) or "1")

        body = "".join(term(c, m) for c, m in factor).lstrip("+")
        return f"({body})"

    def parts(self):
        """Yield the normalization and each factor without expanding products."""
        head = f"A(z) = 2^(-{self.power}/2)"
        if self.hidden:
            head += f" sum_{{u in {{-1,+1}}^{self.hidden}}}"
        yield head
        yield from map(self.format_factor, self.factors)

    def __str__(self):
        return " ".join(self.parts())


@dataclass(frozen=True, slots=True)
class LayeredRing:
    """The compiled nearest-neighbour schedule, retaining only its result and counts."""

    depth: int
    swaps: int
    poly: OutputPolynomial

    def read(self) -> OutputPolynomial:
        """Return the complete immutable result by reference in O(1)."""
        return self.poly

    def first16(self):
        return self.poly.first16()

    def basis_amplitudes(self, k=16):
        """Return candidate (probability, basis address, amplitude) rows."""
        return top16_direct(self.poly, k)


_SINGLE = set("id h x y z s sdg t tdg sx sxdg rx ry rz p u1".split())
_PAIR = set("cx cy cz swap cp cu1 crz rzz".split())
_TRIPLE = {"ccx", "ccz", "cswap"}
_GATES = _SINGLE | _PAIR | _TRIPLE
_ANGLES = set("rx ry rz p u1 cp cu1 crz rzz".split())
_PHASES = {"s": "pi/2", "sdg": "-pi/2", "t": "pi/4", "tdg": "-pi/4"}


def _parse(source):
    """Read flat OpenQASM 2/3, numbering wires in declaration order."""
    source = re.sub(r"//[^\n]*|/\*.*?\*/", " ", source.lstrip("\ufeff"), flags=re.S).strip()
    if not source.endswith(";"):
        raise ValueError("Expected a final semicolon")
    quantum, classical, gates = {}, {}, []
    n, measured = 0, False

    def resolve(arg, registers):
        match = re.fullmatch(r"(\w+)(?:\s*\[\s*(\d+)\s*\])?", arg.strip())
        if not match or match[1] not in registers:
            raise ValueError(f"Unknown operand {arg!r}")
        reg = registers[match[1]]
        if match[2] is None:
            return reg
        index = int(match[2])
        if index >= len(reg):
            raise ValueError(f"Index out of bounds in {arg!r}")
        return (reg[index],)

    for raw in source.split(";"):
        line = raw.strip()
        if not line or re.fullmatch(r'OPENQASM\s+[23](?:\.0)?|include\s+"(?:qelib1|stdgates)\.inc"', line):
            continue
        decl = re.fullmatch(r"([qc]reg)\s+(\w+)\s*\[\s*(\d+)\s*\]", line)
        if decl:
            kind, name, size = decl.groups()
        else:
            decl = re.fullmatch(r"(qubit|bit)\s*(?:\[\s*(\d+)\s*\])?\s+(\w+)", line)
            if decl:
                kind, size, name = decl.groups()
        if decl:
            size = int(size or 1)
            if not size or name in quantum or name in classical:
                raise ValueError(f"Invalid declaration {line!r}")
            if kind in ("qreg", "qubit"):
                quantum[name] = range(n, n + size)
                n += size
            else:
                classical[name] = range(size)
            continue
        if re.match(r"barrier\b", line):
            if line[7:].strip():
                for arg in line[7:].split(","):
                    resolve(arg, quantum)
            gates.append(("barrier", (), None))
            continue
        readout = re.fullmatch(r"measure\s+(.+?)\s*->\s*(.+)", line, re.S)
        assignment = re.fullmatch(r"(?:(.+?)\s*=\s*)?measure\s+(.+)", line, re.S)
        if readout or assignment:
            src, dst = readout.groups() if readout else assignment.groups()[::-1]
            wires = resolve(src, quantum)
            if dst and len(wires) != len(resolve(dst, classical)):
                raise ValueError("Measurement size mismatch")
            measured = True
            continue
        if measured:
            raise ValueError("Only terminal measurements are supported")
        gate = re.fullmatch(r"(\w+)\s*(?:\((.*)\))?\s+(.+)", line, re.S)
        if not gate or gate[1].lower() not in _GATES:
            raise ValueError(f"Unsupported instruction {line!r}")
        name, angle, args = gate[1].lower(), gate[2], gate[3]
        if (angle is not None) != (name in _ANGLES):
            raise ValueError(f"Missing or unexpected angle for {name}")
        if angle is not None:
            angle = angle.strip().replace("π", "pi")
            if not re.fullmatch(r"[+-]?(?:(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|"
                                r"(?:\d+(?:\.\d+)?\s*\*\s*)?pi(?:\s*/\s*0*[1-9]\d*)?)", angle):
                raise ValueError(f"Use radians or a multiple of pi, got {angle!r}")
        regs = [resolve(arg, quantum) for arg in args.split(",")]
        arity = 3 if name in _TRIPLE else 2 if name in _PAIR else 1
        count = max(map(len, regs))
        if len(regs) != arity or any(len(r) not in (1, count) for r in regs):
            raise ValueError(f"Incompatible operands in {line!r}")
        for i in range(count):
            wires = tuple(r[0 if len(r) == 1 else i] for r in regs)
            if len(set(wires)) != arity:
                raise ValueError(f"Repeated wire in {line!r}")
            gates.append((name, wires, angle))
    if not n:
        raise ValueError("Expected at least one qubit")
    return n, gates


def _decompose(gates):
    """Use the converter's exact CCZ phase polynomial for three-wire gates."""
    for name, wires, angle in gates:
        if name not in _TRIPLE:
            yield name, wires, angle
            continue
        a, b, c = wires
        if name == "cswap":
            yield "cx", (c, b), None
        if name != "ccz":
            yield "h", (c,), None
        for op, sites in (
            ("cx", (b, c)), ("tdg", (c,)), ("cx", (a, c)), ("t", (c,)),
            ("cx", (b, c)), ("tdg", (c,)), ("cx", (a, c)), ("t", (b,)),
            ("t", (c,)), ("cx", (a, b)), ("t", (a,)), ("tdg", (b,)),
            ("cx", (a, b)),
        ):
            yield op, sites, None
        if name != "ccz":
            yield "h", (c,), None
        if name == "cswap":
            yield "cx", (c, b), None


def _layers(n, gates):
    """Shortest ring trips with matching slots, restoring logical order."""
    ready = [0] * n
    period = 2 + n % 2
    schedule = []
    swaps = 0

    def place(name, sites, angle=None):
        layer = max(ready[q] for q in sites)
        if len(sites) == 2:
            a, b = sorted(sites)
            left = a if b - a == 1 else b
            slot = 2 if n % 2 and left == n - 1 else left % 2
            layer += (slot - layer) % period
        for q in sites:
            ready[q] = layer + 1
        schedule.append((layer, name, sites, angle))

    for name, sites, angle in _decompose(gates):
        if name == "barrier":
            ready = [max(ready)] * n
        elif len(sites) == 1:
            place(name, sites, angle)
        else:
            a, b = sites
            distance = (b - a) % n
            step = 1 if distance <= n - distance else -1
            trip = []
            while (a + step) % n != b:
                edge = a, (a + step) % n
                trip.append(edge)
                place("swap", edge)
                a = edge[1]
            place(name, (a, b), angle)
            for edge in reversed(trip):
                place("swap", edge)
            swaps += 2 * len(trip)
    schedule.sort(key=lambda gate: gate[0])
    return max(ready), swaps, schedule


def _polynomial(n, gates, start):
    # Reserve bits 1..n for the physical signs. Multiplication of signs
    # is XOR of their masks, including bit 0 for the constant -1.
    wires = [(start >> q) & 1 for q in range(n)]
    paths = power = 0
    factors = []

    def phase(mask, angle):
        nonlocal power
        e = f"exp(i*({angle}))"
        factors.append(((f"(1+{e})", 0), (f"(1-{e})", mask)))
        power += 2

    def rz(mask, angle):
        factors.append(((f"cos(({angle})/2)", 0), (f"i*sin(({angle})/2)", mask ^ 1)))

    def cz(a, b):
        nonlocal power
        # (-1)^(x*y) = (1 + Sx + Sy - Sx*Sy)/2.
        if a < 2 or b < 2:
            if a and b:
                factors.append((("1", b if a == 1 else a),))
        else:
            factors.append((("1", 0), ("1", a), ("1", b), ("1", a ^ b ^ 1)))
            power += 2

    for _, name, sites, angle in gates:
        q = sites[0]
        a = wires[q]
        if name == "id":
            continue
        if name in ("x", "y", "z"):
            if name != "x":
                factors.append((("i" if name == "y" else "1", a),))
            if name != "z":
                wires[q] ^= 1
        elif name in _PHASES or name in ("p", "u1"):
            phase(a, _PHASES.get(name, angle))
        elif name == "rz":
            rz(a, angle)
        elif name in ("h", "sx", "sxdg", "rx", "ry"):
            paths += 1
            t = wires[q] = 1 << (n + paths)
            if name == "h":
                cz(a, t)
                power += 1
            else:
                power += 2
                if name in ("sx", "sxdg"):
                    factors.append((("1", 0), ("i", a ^ t ^ (name == "sxdg"))))
                elif name == "rx":
                    factors.append(((f"exp(-i*({angle})/2)", 0), (f"exp(i*({angle})/2)", a ^ t)))
                else:
                    c, s = f"cos(({angle})/2)", f"sin(({angle})/2)"
                    factors.append(((c, 0), (c, a ^ t), (s, a), (s, t ^ 1)))
        else:
            r = sites[1]
            b = wires[r]
            if name == "swap":
                wires[q], wires[r] = b, a
            elif name == "cz":
                cz(a, b)
            elif name in ("cx", "cy"):
                if name == "cy":
                    factors.append((("1", 0), ("1", a), ("i", b), ("i", a ^ b ^ 1)))
                    power += 2
                wires[r] ^= a
            elif name == "rzz":
                rz(a ^ b, angle)
            elif name == "crz":
                rz(b, f"({angle})/2")
                rz(a ^ b, f"-({angle})/2")
            elif name in ("cp", "cu1"):
                phase(a, f"({angle})/2")
                phase(b, f"({angle})/2")
                phase(a ^ b, f"-({angle})/2")
            else:
                raise ValueError(f"Unsupported gate {name!r}")

    return _align(n, wires, paths, power, factors)


def _align(n, wires, paths, power, factors):
    # Solve z[q] = wire[q] for independent path signs. A dependent
    # output contributes the indicator (1 + chi(row))/2. This only
    # renames coordinates, leaving every free path sign symbolic.
    pivots = {}
    for q, wire in enumerate(wires):
        row = wire ^ (2 << q)
        while row.bit_length() > n + 1:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
        else:
            factors.append((("1", 0), ("1", row)))
            power += 2

    images = []
    visible = (2 << n) - 1

    def substitute(mask):
        result = mask & visible
        rest = mask >> (n + 1)
        while rest:
            bit = rest & -rest
            result ^= images[bit.bit_length() - 1]
            rest ^= bit
        return result

    hidden = 0
    for j in range(n + 1, n + paths + 1):
        if j in pivots:
            images.append(substitute(pivots[j] ^ (1 << j)))
        else:
            hidden += 1
            images.append(1 << (n + hidden))
    aligned = tuple(tuple((coeff, substitute(mask)) for coeff, mask in factor)
                    for factor in factors)
    return OutputPolynomial(n, hidden, power, aligned)


def compile_qasm(source: str, start: int = 0) -> LayeredRing:
    """Route, layer and build one polynomial for the entire prepared state."""
    n, gates = _parse(source)
    if not isinstance(start, int) or start < 0 or start.bit_length() > n:
        raise ValueError(f"Expected an unsigned {n}-bit input")
    depth, swaps, schedule = _layers(n, gates)
    return LayeredRing(depth, swaps, _polynomial(n, schedule, start))


@dataclass(frozen=True, slots=True)
class _Z:
    """a + b sqrt(2) + i(c + d sqrt(2)). Keep each factor's scale outside."""
    a: int = 0
    b: int = 0
    c: int = 0
    d: int = 0

    def __bool__(self):
        return bool(self.a or self.b or self.c or self.d)

    def __neg__(self):
        return _Z(-self.a, -self.b, -self.c, -self.d)

    def __add__(self, other):
        return _Z(self.a+other.a, self.b+other.b, self.c+other.c, self.d+other.d)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, int):
            return _Z(self.a*other, self.b*other, self.c*other, self.d*other)
        a, b, c, d = self.a, self.b, self.c, self.d
        e, f, g, h = other.a, other.b, other.c, other.d
        return _Z(a*e + 2*b*f - c*g - 2*d*h, a*f + b*e - c*h - d*g,
                  a*g + 2*b*h + c*e + 2*d*f, a*h + b*g + c*f + d*e)

_ZERO, _ONE, _I = _Z(), _Z(1), _Z(c=1)


def _rotation(angle):
    """Proportional cosine and sine of half the angle, with exact pi/4 turns."""
    divisor = 2
    # The controlled phase decomposition introduces one further half angle.
    half = re.fullmatch(r"(-?)\((.+)\)/2", angle, re.S)
    if half:
        divisor = -4 if half[1] else 4
        angle = half[2]
    if "pi" in angle:
        prefix, suffix = re.sub(r"\s", "", angle).split("pi")
        multiple = prefix.rstrip("*")
        if multiple in ("", "+", "-"):
            multiple += "1"
        digits = len(multiple.partition(".")[2])
        num = int(multiple.replace(".", ""))
        den = divisor * 10**digits * int(suffix[1:] or 1)
        turns, remainder = divmod(8 * num, den)
        if not remainder:
            # tan(pi/8) = sqrt(2)-1. A common positive scale cancels.
            p, q = ((_ONE, _ZERO), (_ONE, _Z(-1, 1)), (_ONE, _ONE),
                    (_Z(-1, 1), _ONE))[turns % 4]
            for _ in range((turns // 4) % 4):
                p, q = -q, p
            return p, q
        # Reduce whole turns before converting to radians.
        theta = ((num % (2 * abs(den))) / den) * pi
    else:
        theta = float(angle) / divisor
    # Preserve the encoded direction exactly through all subsequent sums.
    p, r = cos(theta).as_integer_ratio()
    q, s = sin(theta).as_integer_ratio()
    common = max(r, s)
    return _Z(p * (common // r)), _Z(q * (common // s))


def _coefficients(factor):
    """Decode only the symbolic forms generated above, without executing text."""
    first = factor[0][0]
    if first in ("1", "i"):
        return [_ONE if c == "1" else _I for c, _ in factor], _ONE
    for prefix, suffix in (("(1+exp(i*(", ")))"), ("exp(-i*(", ")/2)"), ("cos((", ")/2)")):
        if first.startswith(prefix) and first.endswith(suffix):
            p, q = _rotation(first[len(prefix):-len(suffix)])
            break
    else:
        raise ValueError(f"Unrecognized coefficient {first!r}")
    norm = p*p + q*q
    if first.startswith("(1+"):
        phase = (p + _I*q) * (p + _I*q)
        return (norm + phase, norm - phase), norm*norm
    if first.startswith("exp"):
        return (p - _I*q, p + _I*q), norm
    if len(factor) == 4:
        return (p, p, q, q), norm
    return (p, _I*q), norm


def _bits(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def _multiply_scales(values):
    """Balance products of exact rotation weights."""
    while len(values) > 1:
        values = [values[i] * values[i+1] if i+1 < len(values) else values[i]
                  for i in range(0, len(values), 2)]
    return values[0] if values else _ONE


def _scaled(a, b):
    """Return a floating mantissa and binary exponent for a + b sqrt(2)."""
    shift = max(a.bit_length(), b.bit_length())
    base = 1 << shift
    if a*b < 0:
        # Rationalize instead of subtracting nearly equal floats.
        diff = a*a - 2*b*b
        k = diff.bit_length()
        return (diff / (1 << k)) / (a/base - (b/base)*sqrt(2)), k-shift
    return a/base + (b/base)*sqrt(2), shift


@dataclass(frozen=True, slots=True)
class _DecimalAmplitude:
    """Keep both components when the amplitude or its square would underflow."""
    real: Decimal
    imag: Decimal


def _put(poly: dict[int, _Z], mask: int, value: _Z) -> None:
    value = poly.get(mask, _ZERO) + value
    if value:
        poly[mask] = value
    else:
        poly.pop(mask, None)


def _product(left: dict[int, _Z], right: dict[int, _Z]) -> dict[int, _Z]:
    result: dict[int, _Z] = {}
    if len(left) < len(right):
        left, right = right, left
    for a, u in left.items():
        for b, v in right.items():
            _put(result, a ^ b, u * v)
    return result


def _scope(poly: dict[int, _Z]) -> int:
    mask = 0
    for row in poly:
        mask |= row
    return mask


def _fix(poly: dict[int, _Z], bit: int, replacement: int, negative: bool) -> dict[int, _Z]:
    result: dict[int, _Z] = {}
    for mask, value in poly.items():
        if mask & bit:
            mask ^= bit ^ replacement
            if negative:
                value = -value
        _put(result, mask, value)
    return result


def _check(poly: dict[int, _Z]) -> tuple[int, bool] | None:
    if len(poly) == 2:
        (a, x), (b, y) = poly.items()
        if x == y or x == -y:
            return a ^ b, x != y
    return None


def _z_mag(val: _Z) -> float:
    if not val:
        return 0.0
    r = ldexp(*_scaled(val.a, val.b)) if (val.a or val.b) else 0.0
    i = ldexp(*_scaled(val.c, val.d)) if (val.c or val.d) else 0.0
    return sqrt(r * r + i * i)


def _z_to_complex(num: _Z, den: _Z, power: int) -> complex | _DecimalAmplitude:
    """Exact unitary quotient num / (sqrt(den) * 2^(power/2))."""
    if not num:
        return 0j
    den_mant, den_exp = _scaled(den.a, den.b)
    eff_mant = sqrt(den_mant) * (sqrt(2.0) if (den_exp & 1) else 1.0)
    eff_exp = den_exp // 2

    odd_sqrt = sqrt(0.5) if (power & 1) else 1.0
    half_pow = power // 2
    square_limit = sqrt(sys.float_info.min)

    if num.a or num.b:
        re_mant, re_exp = _scaled(num.a, num.b)
        re_shift = re_exp - eff_exp - half_pow
        r = ldexp(re_mant / eff_mant, re_shift) * odd_sqrt
    else:
        re_mant, re_shift, r = 0.0, 0, 0.0

    if num.c or num.d:
        im_mant, im_exp = _scaled(num.c, num.d)
        im_shift = im_exp - eff_exp - half_pow
        i = ldexp(im_mant / eff_mant, im_shift) * odd_sqrt
    else:
        im_mant, im_shift, i = 0.0, 0, 0.0

    if (re_mant and abs(r) < square_limit) or (im_mant and abs(i) < square_limit):
        d_bot = Decimal.from_float(eff_mant)
        d_odd = Decimal.from_float(odd_sqrt)
        dr = (Decimal.from_float(re_mant) / d_bot) * (Decimal(2) ** re_shift) * d_odd if re_mant else Decimal(0)
        di = (Decimal.from_float(im_mant) / d_bot) * (Decimal(2) ** im_shift) * d_odd if im_mant else Decimal(0)
        return _DecimalAmplitude(dr, di)
    return complex(r, i)

def _output_periods(poly):
    """Independent XOR shifts that preserve the entire amplitude, in pivot order."""
    # Only move signs that occur exclusively in CZ factors. Flipping a in
    # (-1)^(a*b) multiplies by (-1)^b. Record that character for each sign.
    fixed = 1
    change = {}
    for f in poly.factors:
        if (len(f) == 4 and f[0] == ("1", 0) and f[1][0] == f[2][0] == "1"
                and f[3] == ("1", f[1][1] ^ f[2][1] ^ 1)):
            a, b = f[1][1], f[2][1]
            for bit in _bits(a & ~1):
                change[bit] = change.get(bit, 0) ^ b ^ int(bool(bit & b))
            for bit in _bits(b & ~1):
                change[bit] = change.get(bit, 0) ^ a
        else:
            for _, mask in f:
                fixed |= mask

    # Reduce characters, hidden signs first (permuting the hidden sum).
    # Bit zero tracks the constant sign, including when both CZ legs flip.
    visible = (2 << poly.n) - 1
    pivots = {}
    for bit in sorted(change, key=lambda bit: (bit <= visible, bit)):
        if bit & fixed:
            continue
        mask = change[bit]
        shift = bit
        while mask:
            pivot = mask.bit_length()
            if pivot not in pivots:
                pivots[pivot] = mask, shift
                break
            other, delta = pivots[pivot]
            mask ^= other ^ ((other & shift).bit_count() & 1)
            shift ^= delta
        else:
            if bit <= visible:
                yield (shift & visible) >> 1

def _take_bucket(remaining, buckets):
    scopes = [(_scope(b),len(b)) for b in buckets]
    def cost(bit):
        degree = size = 0
        for mask, count in scopes:
            if bit & mask:
                degree += 1
                size += count
        return degree, size
    bit = min(remaining,key=cost)
    selected, rest = [], []
    for b,(mask,_) in zip(buckets,scopes):
        (selected if mask & bit else rest).append(b)
    return bit, selected, rest


def top16_direct(poly: OutputPolynomial, k: int = 16):
    visible_mask = (2 << poly.n) - 1
    """Fast deterministic peak candidate finder with targeted hidden-sign interference."""
    decoded = []
    scales = []
    weighted_eqs = []

    # First decode all factors and count how many factors each hidden u bit appears in
    raw_decoded = []
    scales = []
    u_ref_count = {}
    vis_lim = 2 << poly.n

    for factor in poly.factors:
        coeffs, norm = _coefficients(factor)
        scales.append(norm)
        terms = [(c, m) for c, (_, m) in zip(coeffs, factor)]
        raw_decoded.append(terms)
        f_u = 0
        for _, m in terms:
            f_u |= (m & ~1) & ~((2 << poly.n) - 1)
        for ub in _bits(f_u):
            u_ref_count[ub] = u_ref_count.get(ub, 0) + 1

    # Contract low-degree hidden u bits (leaf variables AND small star hubs like BV/QPE ancillas)
    # as long as the contracted factor stays tiny (<= 16 terms), exposing hidden interference peaks!
    active_dicts = []
    for terms in raw_decoded:
        d = {}
        for c, m in terms:
            _put(d, m, c)
        active_dicts.append(d)

    all_u = sorted(u_ref_count.keys())
    contracted_u_count = 0
    for ub in all_u:
        with_u = [d for d in active_dicts if _scope(d) & ub]
        if not with_u:
            continue
        # Only contract if total cross-product size stays <= 16 terms (O(1) memory & time)
        est_size = 1
        for d in with_u:
            est_size *= len(d)
        if est_size <= 512:
            without_u = [d for d in active_dicts if not (_scope(d) & ub)]
            prod = {0: _ONE}
            for d in with_u:
                prod = _product(prod, d)
            summed = {m: v * 2 for m, v in prod.items() if not (m & ub)}
            if summed:
                without_u.append(summed)
            active_dicts = without_u
            contracted_u_count += 1

    decoded = [[(v, m) for m, v in d.items()] for d in active_dicts]

    # Direct Polynomial Contraction -> Block Amplitude Tables -> Top-k Cartesian Readout
    import heapq

    vis_mask = (2 << poly.n) - 1
    proj_buckets: list[dict[int, complex]] = []
    for terms in decoded:
        fd: dict[int, complex] = {}
        for c, m in terms:
            re_v = ldexp(*_scaled(c.a, c.b)) if (c.a or c.b) else 0.0
            im_v = ldexp(*_scaled(c.c, c.d)) if (c.c or c.d) else 0.0
            val = complex(re_v, im_v)
            if m & 1:
                val = -val
            km = m & ~1
            nv = fd.get(km, 0j) + val
            if nv:
                fd[km] = nv
            else:
                fd.pop(km, None)
        if fd:
            proj_buckets.append(fd)

    # 1. Eliminate hidden u variables in float64 via min-degree bucket contraction
    all_proj_u = set()
    for b in proj_buckets:
        for m in b:
            um = m & ~vis_mask
            while um:
                lsb = um & -um
                all_proj_u.add(lsb)
                um ^= lsb

    while all_proj_u:
        ub, with_u, without_u = _take_bucket(all_proj_u, proj_buckets)
        all_proj_u.remove(ub)
        if not with_u:
            continue
        est = 1
        for b in with_u:
            est *= len(b)
            if est > 4096:
                break
        if est > 4096 and len(with_u) > 2:
            for b in with_u:
                nb: dict[int, complex] = {}
                for m, v in b.items():
                    km = m & ~ub
                    nv = nb.get(km, 0j) + v
                    if nv:
                        nb[km] = nv
                    else:
                        nb.pop(km, None)
                if nb:
                    without_u.append(nb)
            proj_buckets = without_u
            continue
        prod_b: dict[int, complex] = {0: 1.0 + 0j}
        for b in with_u:
            nxt_b: dict[int, complex] = {}
            for m1, v1 in prod_b.items():
                for m2, v2 in b.items():
                    km = m1 ^ m2
                    nv = nxt_b.get(km, 0j) + v1 * v2
                    if nv:
                        nxt_b[km] = nv
                    else:
                        nxt_b.pop(km, None)
            prod_b = nxt_b
        summed_b = {m: v * 2.0 for m, v in prod_b.items() if not (m & ub)}
        if summed_b:
            without_u.append(summed_b)
        proj_buckets = without_u

    # 2. Merge overlapping z-factors into independent blocks up to 11 qubits (2048 states/block)
    z_blocks: list[tuple[int, dict[int, complex]]] = []
    for b in proj_buckets:
        sm = 0
        for m in b:
            sm |= m & vis_mask
        if sm:
            z_blocks.append((sm, b))

    merged = True
    while merged:
        merged = False
        for i in range(len(z_blocks)):
            for j in range(i + 1, len(z_blocks)):
                m1, b1 = z_blocks[i]
                m2, b2 = z_blocks[j]
                if (m1 & m2) and (m1 | m2).bit_count() <= 11:
                    nb: dict[int, complex] = {}
                    for k1, v1 in b1.items():
                        for k2, v2 in b2.items():
                            km = k1 ^ k2
                            nv = nb.get(km, 0j) + v1 * v2
                            if nv:
                                nb[km] = nv
                            else:
                                nb.pop(km, None)
                    z_blocks[i] = (m1 | m2, nb)
                    z_blocks.pop(j)
                    merged = True
                    break
            if merged:
                break

    # 3. Evaluate each z-block via fast FWHT on its local support bits and take top-k Cartesian product
    block_tables: list[list[tuple[float, int]]] = []
    covered_z = 0
    for sm, b in z_blocks:
        covered_z |= sm
        q_bits = list(_bits(sm))
        nbits = len(q_bits)
        size = 1 << nbits
        bit_pos = {qb: idx for idx, qb in enumerate(q_bits)}
        vec = [0j] * size
        for m, v in b.items():
            loc = 0
            mm = m & sm
            while mm:
                lsb = mm & -mm
                loc |= 1 << bit_pos[lsb]
                mm ^= lsb
            vec[loc] += v
        step = 1
        while step < size:
            for i in range(0, size, step << 1):
                for j in range(i, i + step):
                    u_v = vec[j]
                    w_v = vec[j + step]
                    vec[j] = u_v + w_v
                    vec[j + step] = u_v - w_v
            step <<= 1
        tbl: list[tuple[float, int]] = []
        for loc in range(size):
            p_val = vec[loc].real * vec[loc].real + vec[loc].imag * vec[loc].imag
            if p_val > 0.0:
                x_sub = 0
                for idx, qb in enumerate(q_bits):
                    if (loc >> idx) & 1:
                        x_sub |= (qb >> 1)
                tbl.append((p_val, x_sub))
        tbl.sort(key=lambda t: -t[0])
        if tbl:
            block_tables.append(tbl[:k])

    unconstrained_q = [q for q in range(poly.n) if not (covered_z & (1 << (q + 1)))]
    for q in unconstrained_q:
        block_tables.append([(1.0, 0), (1.0, 1 << q)])

    candidates = []
    seen = set()
    if block_tables:
        init_prob = 1.0
        for tbl in block_tables:
            init_prob *= tbl[0][0]
        pq = [(-init_prob, (0,) * len(block_tables))]
        visited_idx = {(0,) * len(block_tables)}
        pool_cands = []
        pool_seen = set()
        pool_cap = max(k * 8, 128)
        while pq and len(pool_cands) < pool_cap:
            neg_p, idxs = heapq.heappop(pq)
            x_val = 0
            for b_i, row_i in enumerate(idxs):
                x_val |= block_tables[b_i][row_i][1]
            if x_val not in pool_seen:
                pool_seen.add(x_val)
                pool_cands.append(x_val)
            for b_i in range(len(block_tables)):
                if idxs[b_i] + 1 < len(block_tables[b_i]):
                    nxt_idxs = idxs[:b_i] + (idxs[b_i] + 1,) + idxs[b_i + 1:]
                    if nxt_idxs not in visited_idx:
                        visited_idx.add(nxt_idxs)
                        np = 1.0
                        for bi2, ri2 in enumerate(nxt_idxs):
                            np *= block_tables[bi2][ri2][0]
                        heapq.heappush(pq, (-np, nxt_idxs))

        # Rescore pool_cands against ALL contracted z-factors (including cross-block couplings) in float64
        all_z_items = [[(m & vis_mask, v) for m, v in b.items()] for b in proj_buckets if any(m & vis_mask for m in b)]
        rescored = []
        for xv in pool_cands:
            zn = xv << 1
            amp_f = 1.0 + 0j
            for items in all_z_items:
                acc = 0j
                for m, v in items:
                    acc = acc - v if ((m & zn).bit_count() & 1) else acc + v
                amp_f *= acc
                if amp_f == 0j:
                    break
            rescored.append((amp_f.real * amp_f.real + amp_f.imag * amp_f.imag, xv))
        rescored.sort(key=lambda t: -t[0])
        for _, xv in rescored[:k]:
            if xv not in seen:
                seen.add(xv)
                candidates.append(xv)
    if not candidates:
        candidates = [0]

    # Compute peak hidden assignment u_base for fallback pinning on treewidth > 18 components
    u_base = 0
    for terms in decoded:
        u_supp = 0
        for _, m in terms:
            u_supp |= (m & ~visible_mask & ~1)
        if u_supp and u_supp.bit_count() == 1:
            (c0, m0), (c1, m1) = terms[0], terms[1] if len(terms) > 1 else (_ZERO, 0)
            s0 = -c0 if (m0 & 1) else c0
            s1 = -c1 if (m1 & 1) else c1
            if _z_mag(s0 - s1) > _z_mag(s0 + s1):
                u_base |= u_supp

    if len(candidates) < k and ((1 << poly.n) - 1) not in seen:
        seen.add((1 << poly.n) - 1)
        candidates.append((1 << poly.n) - 1)

    factor_u_masks = []
    all_u_mask = 0
    for terms in decoded:
        fm = 0
        for _, m in terms:
            fm |= m & ~1
        um = fm & ~visible_mask
        factor_u_masks.append(um)
        all_u_mask |= um

    u_nodes = sorted(_bits(all_u_mask))
    visited_u = set()
    components = []
    for start_u in u_nodes:
        if start_u in visited_u:
            continue
        comp_mask = start_u
        queue = [start_u]
        visited_u.add(start_u)
        while queue:
            curr = queue.pop()
            for um in factor_u_masks:
                if um & curr:
                    for nxt in _bits(um & ~comp_mask):
                        visited_u.add(nxt)
                        comp_mask |= nxt
                        queue.append(nxt)
        comp_bits = sorted(_bits(comp_mask))
        comp_factors = [terms for terms, um in zip(decoded, factor_u_masks) if um & comp_mask]
        components.append((comp_bits, comp_factors))

    pure_z_factors = [terms for terms, um in zip(decoded, factor_u_masks) if not um]
    unreferenced_u = poly.hidden - len(u_nodes) - contracted_u_count
    comp_z_masks = [
        _scope(m for terms in cf for _, m in terms) & visible_mask & ~1
        for _, cf in components
    ]
    comp_cache: dict[tuple[int, int], tuple[_Z, int]] = {}
    denom = _multiply_scales(scales)

    def _try_algebraic_z8(z_neg: int) -> complex | _DecimalAmplitude | None:
        poly_z8: dict[int, int] = {}
        deltas: list[int] = []
        i_count = 0
        extra_pow2 = 0

        def add_z8(mono: int, coeff: int) -> None:
            c = (poly_z8.get(mono, 0) + coeff) & 7
            if c:
                poly_z8[mono] = c
            else:
                poly_z8.pop(mono, None)

        def xor_to_z8(u_mask: int, cb: int) -> list[tuple[int, int]]:
            sgn = -1 if cb else 1
            bits = list(_bits(u_mask))
            out = [(0, 1)] if cb else []
            for i, b1 in enumerate(bits):
                out.append((b1, sgn & 7))
                for j in range(i + 1, len(bits)):
                    out.append((b1 | bits[j], (-2 * sgn) & 7))
                    for l in range(j + 1, len(bits)):
                        out.append((b1 | bits[j] | bits[l], 4))
            return out

        def mul_z8(t1, t2, scale: int) -> None:
            for m1, c1 in t1:
                for m2, c2 in t2:
                    if (scale*c1*c2)&7: add_z8(m1 | m2, scale * c1 * c2)

        def eval_vis(mask: int) -> tuple[int, int]:
            return (mask & ~visible_mask & ~1), ((mask & (z_neg | 1)).bit_count() & 1)

        z8_ang = {"pi": 4, "-pi": 4, "3*pi/4": 3, "-3*pi/4": 5, "pi/2": 2, "-pi/2": 6,
                  "pi/4": 1, "-pi/4": 7, "(pi/2)/2": 1, "-(pi/2)/2": 7,
                  "(3*pi/2)/2": 3, "-(3*pi/2)/2": 5, "(pi)/2": 2, "-(pi)/2": 6}

        for factor in poly.factors:
            f0 = factor[0][0]
            if f0 in ("1", "i"):
                if len(factor) == 1:
                    if factor[0][0] == "i":
                        i_count += 1
                    um, cb = eval_vis(factor[0][1])
                    for m, c in xor_to_z8(um, cb):
                        add_z8(m, 4 * c)
                elif len(factor) == 2 and factor[0] == ("1", 0) and factor[1][0] == "1":
                    um, cb = eval_vis(factor[1][1])
                    deltas.append(um | cb)
                    extra_pow2 += 1
                elif len(factor) == 4 and all(c == "1" for c, _ in factor):
                    ax, ac = eval_vis(factor[1][1])
                    bx, bc = eval_vis(factor[2][1])
                    for ma in _bits(ax | ac):
                        for mb in _bits(bx | bc):
                            add_z8((ma | mb) & ~1, 4)
                    extra_pow2 += 1
                else:
                    return None
            elif f0.startswith("(1+exp(i*(") and f0.endswith(")))"):
                ang = re.sub(r"\s", "", f0[10:-3])
                if ang not in z8_ang:
                    return None
                um, cb = eval_vis(factor[1][1])
                for m, c in xor_to_z8(um, cb):
                    add_z8(m, z8_ang[ang] * c)
                extra_pow2 += 1
            else:
                return None

        d_piv = {}
        for d in deltas:
            cur = d
            while cur > 1:
                piv = 1 << (cur.bit_length() - 1)
                if piv in d_piv:
                    cur ^= d_piv[piv]
                else:
                    d_piv[piv] = cur
                    break
            else:
                if cur == 1:
                    return 0j

        for piv in sorted(d_piv, reverse=True):
            sub = d_piv[piv] ^ piv
            sub_t = xor_to_z8(sub & ~1, sub & 1)
            for m, c in [(m, c) for m, c in poly_z8.items() if m & piv]:
                del poly_z8[m]
                for sm, sc in sub_t:
                    add_z8((m ^ piv) | sm, c * sc)

        rem_u = {1 << (poly.n + 1 + h) for h in range(poly.hidden)} - set(d_piv)
        sum_p2 = s2_p = 0
        while rem_u:
            lu = next((u for u in rem_u if all((m == u) or not (m & u) for m in poly_z8)), None)
            if lu is not None:
                c = poly_z8.pop(lu, 0)
                rem_u.remove(lu)
                if c == 4: return 0j
                if c == 0: sum_p2 += 1
                elif c in (2, 6): s2_p += 1; add_z8(0, 1 if c == 2 else 7)
                else: return None
                continue
            pair = None
            for uk in rem_u:
                inc = [(m, c) for m, c in poly_z8.items() if m & uk]
                if not inc: pair = (uk, 0, 0); break
                if any(m.bit_count() > 2 or (c & 1) for m, c in inc): continue
                qk = [(m ^ uk, c) for m, c in inc if m != uk]
                z8p = [nb for nb, c in qk if c in (2, 6)]
                if len(z8p) == 1:
                    uj = z8p[0]; ac = next(c for nb, c in qk if nb == uj)
                    if all(m.bit_count() <= 2 and not (c & 1) and (m in (uj, uk | uj) or c == 4) for m, c in poly_z8.items() if m & uj):
                        pair = (uk, uj, ac); break
                elif not z8p and qk:
                    uj = qk[0][0]
                    if all(m.bit_count() <= 2 and c == 4 for m, c in poly_z8.items() if m & uj):
                        pair = (uk, uj, 4); break
            if pair is None:
                return None
            uk, uj, ac = pair
            if uj == 0: rem_u.remove(uk); sum_p2 += 1; continue
            R = 0
            for m, _ in list(poly_z8.items()):
                if (m & uk) and m not in (uk, uk | uj): R ^= (m ^ uk)
            S = 0
            for m, _ in list(poly_z8.items()):
                if (m & uj) and m not in (uj, uk | uj): S ^= (m ^ uj)
            ck, cj = poly_z8.get(uk, 0), poly_z8.get(uj, 0)
            for m in [m for m in poly_z8 if m & (uk | uj)]: del poly_z8[m]
            rem_u.remove(uk); rem_u.remove(uj)
            if ac == 4 and ck in (0, 4) and cj in (0, 4):
                mul_z8(xor_to_z8(R, ck >> 2), xor_to_z8(S, cj >> 2), 4)
                sum_p2 += 1
            else:
                phis, mags = {}, set()
                for r in (0, 1):
                    for s in (0, 1):
                        e1, e2 = (4 * r + ck) & 7, (4 * s + cj) & 7
                        e3 = (ac + e1 + e2) & 7
                        v = (1.0 + complex(cos(e1 * pi / 4), sin(e1 * pi / 4))
                             + complex(cos(e2 * pi / 4), sin(e2 * pi / 4))
                             + complex(cos(e3 * pi / 4), sin(e3 * pi / 4)))
                        ms = round(v.real * v.real + v.imag * v.imag)
                        if ms == 0: return 0j
                        mags.add(ms)
                        phis[(r, s)] = int(round(atan2(v.imag, v.real) / (pi / 4))) & 7
                if len(mags) != 1: return None
                ms = next(iter(mags))
                if ms == 4: sum_p2 += 1
                elif ms == 8: sum_p2 += 1; s2_p += 1
                else: return None
                p00 = phis[(0, 0)]
                p10, p01 = (phis[(1, 0)] - p00) & 7, (phis[(0, 1)] - p00) & 7
                p11 = (phis[(1, 1)] - phis[(1, 0)] - phis[(0, 1)] + p00) & 7
                add_z8(0, p00)
                tR, tS = xor_to_z8(R, 0), xor_to_z8(S, 0)
                if p10:
                    for m, c in tR: add_z8(m, p10 * c)
                if p01:
                    for m, c in tS: add_z8(m, p01 * c)
                if p11: mul_z8(tR, tS, p11)

        ang = ((poly_z8.get(0, 0) & 7) * pi / 4.0) + (i_count * pi / 2.0)
        nhp = poly.power - 2 * sum_p2 - 2 * extra_pow2 - s2_p
        mag = ldexp(1.0, -(nhp // 2)) * (sqrt(0.5) if (nhp & 1) else 1.0)
        return complex(cos(ang) * mag, sin(ang) * mag)
    z8_eligible = all(
        f[0][0] in ("1", "i") or (f[0][0].startswith("(1+exp(i*(") and f[0][0].endswith(")))"))
        for f in poly.factors
    )

    def eval_word(x: int) -> complex | _DecimalAmplitude:
        if z8_eligible:
            alg = _try_algebraic_z8(x << 1)
            if alg is not None:
                return alg
        z_neg = x << 1
        total_val = _ONE

        for terms in pure_z_factors:
            acc = _ZERO
            for c, m in terms:
                acc = acc - c if ((m & (z_neg | 1)).bit_count() & 1) else acc + c
            if not acc:
                return 0j
            total_val = total_val * acc

        extra_unsummed = unreferenced_u
        for comp_idx, (comp_bits, comp_factors) in enumerate(components):
            cache_key = (comp_idx, z_neg & comp_z_masks[comp_idx])
            if cache_key in comp_cache:
                c_val, c_unsummed = comp_cache[cache_key]
                if not c_val:
                    return 0j
                total_val = total_val * c_val
                extra_unsummed += c_unsummed
                continue
            comp_start_unsummed = extra_unsummed

            buckets = []
            for terms in comp_factors:
                d = {}
                for c, m in terms:
                    val = -c if ((m & (z_neg | 1)).bit_count() & 1) else c
                    _put(d, m & ~visible_mask & ~1, val)
                if not d:
                    return 0j
                buckets.append(d)

            rem_u = set(comp_bits)
            while rem_u:
                best_u, with_u, without_u = _take_bucket(rem_u, buckets)
                if not with_u:
                    rem_u.remove(best_u)
                    extra_unsummed += 1
                    continue

                est_terms = 1
                for b in with_u:
                    est_terms *= len(b)
                    if est_terms > 262144:
                        break

                if est_terms > 262144 and len(with_u) > 2:
                    print("pin",best_u,est_terms,len(with_u))
                    pin_neg = bool(u_base & best_u)
                    pos_norm_sq = 1.0
                    neg_norm_sq = 1.0
                    for b in with_u:
                        p_b = _fix(b, best_u, 0, False)
                        n_b = _fix(b, best_u, 0, True)
                        pos_norm_sq *= sum(_z_mag(v) ** 2 for v in p_b.values())
                        neg_norm_sq *= sum(_z_mag(v) ** 2 for v in n_b.values())
                        pinned = n_b if pin_neg else p_b
                        if not pinned:
                            return 0j
                        without_u.append(pinned)
                    if pos_norm_sq > 0.0 and neg_norm_sq > 0.0 and abs(pos_norm_sq - neg_norm_sq) < 1e-7 * max(pos_norm_sq, neg_norm_sq):
                        extra_unsummed += 1
                    buckets = without_u
                    rem_u.remove(best_u)
                    continue

                prod = {0: _ONE}
                for b in with_u:
                    prod = _product(prod, b)
                summed = {m: v * 2 for m, v in prod.items() if not (m & best_u)}
                if not summed:
                    return 0j
                without_u.append(summed)
                buckets = without_u
                rem_u.remove(best_u)

            c_val = _ONE
            for b in buckets:
                c_val = c_val * b.get(0, _ZERO)
            c_unsummed = extra_unsummed - comp_start_unsummed
            comp_cache[cache_key] = (c_val, c_unsummed)
            if not c_val:
                return 0j
            total_val = total_val * c_val

        return _z_to_complex(total_val, denom, poly.power - extra_unsummed)
    rows = []
    with localcontext() as ctx:
        ctx.Emin, ctx.Emax = MIN_EMIN, MAX_EMAX
        for x in candidates:
            amp = eval_word(x)
            prob = amp.real * amp.real + amp.imag * amp.imag
            rows.append((prob, x, amp))
        for delta in _output_periods(poly):
            for p, x, a in rows.copy():
                if x ^ delta not in seen:
                    seen.add(x ^ delta)
                    rows.append((p, x ^ delta, a))
            rows.sort(key=lambda r: (-r[0], r[1]))
            del rows[k:]
        rows.sort(key=lambda r: (-r[0], r[1]))
    return rows[:k]

def _listing(ring):
    poly = ring.read()
    return tuple((str(i), poly.format_factor(factor))
                 for i, factor in enumerate(poly.first16(), 1))


def _position_text(ring):
    return "Position\tWalsh factor\n" + "\n".join("\t".join(row) for row in _listing(ring))


_AMP_HEADERS = ("Address", "Basis state", "Amplitude", "Probability")


def _amplitude_rows(ring, candidates, precision=10):
    n = ring.read().n
    for prob, x, amp in candidates:
        yield (str(x), f"{x:0{n}b}", f"{amp.real:.{precision}g}{amp.imag:+.{precision}g}i",
               f"{prob:.{precision}g}")


def _amplitude_text(ring, candidates):
    rows = _amplitude_rows(ring, candidates, 17)
    return "Candidate address\tBasis state\tEstimated amplitude\tEstimated probability\n" + "\n".join(
        "\t".join(row) for row in rows)


_EXAMPLE = """OPENQASM 3.0;
include "stdgates.inc";

qubit[5] q;
bit[5] c;

// Prepare and entangle
h q;
cx q[0], q[3];
cz q[1], q[2];
t q[1];

// Recombine
ry(pi/4) q[4];
h q[1];
cx q[1], q[4];

c = measure q;
"""


def run_gui(filename=None, start=0):
    """Desktop editor. The CLI and Python API do not require Qt."""
    from threading import Thread

    try:
        from PyQt5 import QtCore as C, QtGui as G, QtWidgets as W
    except ImportError as exc:
        raise RuntimeError("The desktop editor needs PyQt5. Install with python -m pip install PyQt5") from exc

    class Build(C.QObject):
        built = C.pyqtSignal(object)
        finished = C.pyqtSignal()

        def __init__(self, source, basis):
            super().__init__()
            self.source, self.basis = source, basis
            self.error = None

        def start(self):
            # A wide factor can take a long time. Keep the GUI free to close.
            Thread(target=self.run, daemon=True).start()

        def run(self):
            try:
                timer = C.QElapsedTimer()
                timer.start()
                self.ring = compile_qasm(self.source, int(self.basis or "0", 0))
                self.built.emit(self.ring)
                self.candidates = self.ring.basis_amplitudes()
                self.ms = timer.elapsed()
            except Exception as exc:
                self.error = str(exc) or type(exc).__name__
            self.finished.emit()

    # Emerald (160°) is the primary ink for actions, gates and output signs.
    mint = "#55edba"
    violet = "#c1b1ff"
    icons = {
        "wid": '<g transform="rotate(32 12 12)"><ellipse cx="8" cy="12" rx="5" ry="10" '
               'opacity=".55"/><ellipse cx="12" cy="12" rx="5" ry="10" opacity=".8"/>'
               '<ellipse cx="16" cy="12" rx="5" ry="10"/></g>',
        "open": '<path d="M3 19V5h7l2 3h8v3M3 19l3-8h16l-3 8z"/>',
        "play": '<path d="M6 4l13 8-13 8z" fill="#06251b"/>',
        "code": '<path d="m7 6-5 6 5 6m10-12 5 6-5 6M14 3l-4 18"/>',
        "example": '<path d="M12 6Q7 3 2 5v14q5-2 10 1 5-3 10-1V5q-5-2-10 1v14"/>',
        "pulse": '<path d="M2 12h4l4-9 4 18 4-9h4"/>',
        "copy": '<rect x="8" y="8" width="13" height="13" rx="2"/><path d="M5 16H3V3h13v2"/>',
        "save": '<path d="M12 3v12m-5-5 5 5 5-5M3 15v5h18v-5"/>',
        "qubits": '<circle cx="12" cy="12" r="9"/><ellipse cx="12" cy="12" rx="9" ry="3.6" '
                  'transform="rotate(-35 12 12)"/>',
        "layers": '<path d="m2 7 10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5"/>',
        "swaps": '<path d="M3 7h18l-4-4m4 14H3l4 4"/>',
        "hidden": '<path d="M3 3l18 18M9 5.5C15 4 19 7 22 12l-3 4M5 8l-3 4q6 10 14 6"/>',
        "factors": '<path d="M18 6V4H6l7 8-7 8h12v-2"/>',
        "info": '<circle cx="12" cy="12" r="9"/><path d="M12 16v-5m0-3v-.2"/>',
    }

    def icon(name, color=mint, padding=0):
        # Keep the standalone editor's artwork scalable and local.
        width = 24 + padding
        svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} 24" '
               f'width="{width * 4}" height="96" '
               f'fill="none" stroke="{color}" stroke-width="1.8" stroke-linejoin="round" '
               f'stroke-linecap="round">{icons[name]}</svg>')
        pixmap = G.QPixmap()
        pixmap.loadFromData(svg.encode(), "SVG")
        return G.QIcon(pixmap)

    class Wave(W.QWidget):
        """Static interference lines in the flexible space between the title and actions."""
        def paintEvent(self, event):
            w, h = self.width(), self.height()
            if w < 150:
                return
            painter = G.QPainter(self)
            painter.setRenderHint(G.QPainter.Antialiasing)
            ink = G.QLinearGradient(0, 0, w, 0)
            for x, alpha in ((0, 0), (.14, 26), (.48, 128), (.76, 80), (1, 0)):
                ink.setColorAt(x, G.QColor(85, 237, 186, alpha))
            painter.setPen(G.QPen(ink, .85))
            for i in range(22):
                t = i / 21
                path = G.QPainterPath(C.QPointF(0, h * (.35 + .3 * t)))
                path.cubicTo(w * .19, h * (1.2 - t), w * (.19 + .1 * t), h * (t - .25),
                             w * .37, h * (.52 + .15 * t))
                path.cubicTo(w * (.51 - .04 * t), h * (1.65 - 2 * t), w * (.52 + .08 * t),
                             h * (1.95 * t - .7), w * .66, h * (.32 + .34 * t))
                path.cubicTo(w * .8, h * (1.5 - t), w * .81, h * (t - .27), w, h * (.7 - .35 * t))
                painter.drawPath(path)

    class MetricBand(W.QFrame):
        def resizeEvent(self, event):
            super().resizeEvent(event)
            for symbol in self.findChildren(W.QLabel, "metricIcon"):
                symbol.setVisible(self.width() >= 545)

    class CandidateTable(W.QTableWidget):
        """Share spare space between columns, preserving room for long values."""
        def fit(self):
            header = self.horizontalHeader()
            widths = [max(header.sectionSizeHint(i), self.sizeHintForColumn(i))
                      for i in range(self.columnCount())]
            # More space for the longer numeric columns than for the address.
            weights = (1, 3, 3, 3)
            extra, remainder = divmod(max(0, self.viewport().width() - sum(widths)), sum(weights))
            widths[-1] += remainder
            for i, weight in enumerate(weights):
                self.setColumnWidth(i, widths[i] + extra * weight)
            height = self.viewport().height() // max(1, self.rowCount())
            self.verticalHeader().setDefaultSectionSize(max(24, min(42, height)))

        def resizeEvent(self, event):
            super().resizeEvent(event)
            self.fit()

    class BasisDigits(W.QStyledItemDelegate):
        """Distinguish set bits when there's room, keeping the item's text intact."""
        def paint(self, painter, option, index):
            bits = index.data()
            rect = option.rect.adjusted(6, 0, -6, 0)
            if not bits or rect.width() < len(bits) * 14:
                return super().paint(painter, option, index)
            style = W.QStyleOptionViewItem(option)
            self.initStyleOption(style, index)
            style.text = ""
            option.widget.style().drawControl(W.QStyle.CE_ItemViewItem, style, painter, option.widget)
            painter.save()
            painter.setRenderHint(G.QPainter.Antialiasing)
            painter.setFont(style.font)
            step = min(19, rect.width() // len(bits))
            height = min(24, rect.height() - 4)
            x = rect.center().x() - step * len(bits) // 2
            for bit in bits:
                cell = C.QRect(x + 1, rect.center().y() - height // 2, step - 2, height)
                painter.setPen(C.Qt.NoPen)
                painter.setBrush(G.QColor("#18523f" if bit == "1" else "#1a2b25"))
                painter.drawRoundedRect(cell, 4, 4)
                painter.setPen(G.QColor("#80ffd3" if bit == "1" else "#b2c9c0"))
                painter.drawText(cell, C.Qt.AlignCenter, bit)
                x += step
            painter.restore()

    class LineNumbers(W.QWidget):
        def paintEvent(self, event):
            editor = self.parentWidget()
            painter = G.QPainter(self)
            painter.setPen(G.QColor("#23342e"))
            painter.drawLine(self.width() - 1, 0, self.width() - 1, self.height())
            current = editor.textCursor().blockNumber() if editor.hasFocus() else -1
            block = editor.firstVisibleBlock()
            while block.isValid():
                top = editor.blockBoundingGeometry(block).translated(editor.contentOffset()).top()
                if top >= event.rect().bottom() + 1:
                    break
                number = block.blockNumber()
                painter.setPen(G.QColor(mint if number == current else "#728a81"))
                painter.drawText(0, round(top), self.width() - 13, editor.fontMetrics().height(),
                                 C.Qt.AlignRight | C.Qt.AlignVCenter, str(number + 1))
                block = block.next()

    class Editor(W.QPlainTextEdit):
        """Color only visible lines, including on very large circuits."""
        def __init__(self, result=False):
            super().__init__()
            self.setReadOnly(result)
            self.setFont(G.QFont("monospace"))
            self.document().setDocumentMargin(17)
            self.rules = ([(r"z\[\d+\]", mint), (r"u\[\d+\]", violet),
                           (r"^A\(z\)|^  ×|sum_", "#88d6ff")] if result else
                          [(r"\b(?:OPENQASM|include|qubit|bit|qreg|creg|measure)\b", violet),
                           (r"^\s*(?:" + "|".join(sorted(_GATES)) + r")\b", mint),
                           (r'".*?"|\b(?:\d+|pi)\b', "#ffd190"), (r"//.*", "#859f95")])
            self.gutter = None if result else LineNumbers(self)
            if self.gutter:
                self.blockCountChanged.connect(self.layout_gutter)
                self.cursorPositionChanged.connect(self.gutter.update)
            self.textChanged.connect(self.highlight)
            self.updateRequest.connect(self.update_visible_lines)

        def update_visible_lines(self, rect, dy):
            if self.gutter:
                self.gutter.update()
            # Cursor jumps can scroll the viewport while Qt blocks scrollbar signals.
            if dy:
                self.highlight()

        def layout_gutter(self):
            digits = max(2, len(str(self.blockCount())))
            width = self.fontMetrics().horizontalAdvance("9") * digits + 28
            self.setViewportMargins(width, 0, 0, 0)
            rect = self.contentsRect()
            self.gutter.setGeometry(rect.left(), rect.top(), width, rect.height())

        def resizeEvent(self, event):
            super().resizeEvent(event)
            if self.gutter:
                self.layout_gutter()
            self.highlight()

        def highlight(self):
            selections = []
            block = self.firstVisibleBlock()
            while block.isValid() and self.blockBoundingGeometry(block).translated(
                    self.contentOffset()).top() < self.viewport().height():
                text = block.text()
                for pattern, color in self.rules:
                    for match in re.finditer(pattern, text):
                        span = W.QTextEdit.ExtraSelection()
                        span.cursor = G.QTextCursor(block)
                        span.cursor.setPosition(block.position() + match.start())
                        span.cursor.setPosition(block.position() + match.end(), G.QTextCursor.KeepAnchor)
                        span.format.setForeground(G.QColor(color))
                        selections.append(span)
                block = block.next()
            self.setExtraSelections(selections)

    def label(text, role=""):
        item = W.QLabel(text)
        item.setTextFormat(C.Qt.PlainText)
        item.setObjectName(role)
        return item

    def glyph(name, size=18, color=mint):
        item = label("")
        item.setPixmap(icon(name, color).pixmap(size, size))
        return item

    def button(text, action, symbol, key=None):
        item = W.QPushButton(text)
        item.setIcon(icon(symbol, "#06251b" if symbol == "play" else "#bfdbd1", padding=5))
        item.setIconSize(C.QSize(21, 17))
        item.setCursor(C.Qt.PointingHandCursor)
        item.clicked.connect(action)
        if key:
            item.setToolTip(key)
            W.QShortcut(G.QKeySequence(key), window, activated=item.click)
        return item

    def panel(title, symbol):
        frame = W.QFrame()
        frame.setObjectName("panel")
        split.addWidget(frame)
        column = W.QVBoxLayout(frame)
        column.setContentsMargins(1, 1, 1, 1)
        column.setSpacing(0)
        row = W.QHBoxLayout()
        row.setSpacing(8)
        row.setContentsMargins(18, 13, 14, 13)
        row.addWidget(glyph(symbol, 21))
        row.addWidget(label(title, "heading"))
        row.addStretch()
        column.addLayout(row)
        return column, row

    def message(text, error=False):
        status.setText(text)
        status.setStyleSheet("color: #ff9b94" if error else "color: #adc3bb")
        dot.setStyleSheet("background: #ff9b94; border: 3px solid #45282a; border-radius: 7px"
                          if error else "background: #55edba; border: 3px solid #183e32; border-radius: 7px")

    def invalidate():
        window.ring = None
        window.candidates = ()
        amplitudes.setRowCount(0)
        amplitudes.fit()
        table.setRowCount(0)
        result.clear()
        for value in counts:
            value.setText("–")
        copy.setEnabled(False)
        save.setEnabled(False)
        message("Ready to build")

    def load(path=None):
        try:
            source = path.read_text(encoding="utf-8-sig") if path else _EXAMPLE
        except (OSError, UnicodeError) as exc:
            message(str(exc), True)
            return
        window.setWindowTitle(f"Wid V7  ·  {path.name if path else 'Ring interference'}")
        editor.setPlainText(source)
        build()

    def choose():
        path, _ = W.QFileDialog.getOpenFileName(window, "Open circuit", "",
                                                "OpenQASM (*.qasm *.qasm2 *.qasm3 *.txt);;All files (*)")
        if path:
            load(Path(path))

    def busy(active):
        editor.setReadOnly(active)
        for widget in (example, open_file, basis, run):
            widget.setEnabled(not active)
        run.setText("Building…" if active else "Build polynomial")

    def build():
        invalidate()
        tabs.setCurrentIndex(0)
        busy(True)
        message("Routing gates and building the polynomial…")
        window.job = Build(editor.toPlainText(), basis.text().strip())
        window.job.built.connect(show_polynomial, C.Qt.QueuedConnection)
        window.job.finished.connect(finish, C.Qt.QueuedConnection)
        window.job.start()

    def show_polynomial(ring):
        window.ring = ring
        poly = ring.read()
        for item, count in zip(counts, (poly.n, ring.depth, ring.swaps, poly.hidden, len(poly.factors))):
            item.setText(f"{count:,}")
        rows = _listing(ring)
        table.setRowCount(len(rows))
        for row, (position, factor) in enumerate(rows):
            index = W.QTableWidgetItem(position)
            index.setForeground(G.QColor(mint))
            index.setTextAlignment(C.Qt.AlignCenter)
            table.setItem(row, 0, index)
            item = W.QTableWidgetItem(factor)
            item.setToolTip(factor)
            table.setItem(row, 1, item)
        table.resizeRowsToContents()
        update_view()
        run.setText("Evaluating…")
        message("Polynomial ready   ·   Evaluating candidate basis addresses…")

    def finish():
        job, window.job = window.job, None
        busy(False)
        if job.error:
            if window.ring is not None:
                tabs.setCurrentWidget(expression)
                message(f"Candidate evaluation failed — {job.error}", True)
            else:
                message(job.error, True)
            return
        window.candidates = job.candidates
        amplitudes.setRowCount(len(job.candidates))
        for row, values in enumerate(_amplitude_rows(job.ring, job.candidates)):
            for col, text in enumerate(values):
                item = W.QTableWidgetItem(text)
                item.setToolTip(text)
                item.setTextAlignment(C.Qt.AlignCenter if col < 2 else C.Qt.AlignRight | C.Qt.AlignVCenter)
                if col in (0, 3):
                    item.setForeground(G.QColor(mint))
                amplitudes.setItem(row, col, item)
        amplitudes.fit()
        update_view()
        message(f"{len(job.candidates)} basis candidates   ·   Built and evaluated in {job.ms:,} ms")

    def update_view():
        current = tabs.currentWidget()
        full = current is expression
        if full and window.ring is not None and result.document().isEmpty():
            result.setPlainText("\n\n  × ".join(window.ring.read().parts()))
        rows = amplitudes.rowCount() if current is estimates else table.rowCount()
        enabled = window.ring is not None and (full or rows > 0)
        copy.setEnabled(enabled)
        save.setEnabled(enabled)

    def export_text():
        if tabs.currentWidget() is estimates:
            return _amplitude_text(window.ring, window.candidates)
        if tabs.currentWidget() is expression:
            return str(window.ring.read())
        return _position_text(window.ring)

    def copy_result():
        app.clipboard().setText(export_text())
        message("Copied " + tabs.tabText(tabs.currentIndex()))

    def save_result():
        name = ("amplitudes.tsv", "positions.tsv", "polynomial.txt")[tabs.currentIndex()]
        path, _ = W.QFileDialog.getSaveFileName(window, "Save results", name, "Text (*.txt *.tsv)")
        if path:
            try:
                Path(path).write_text(export_text() + "\n", encoding="utf-8")
                message(f"Saved {Path(path).name}")
            except OSError as exc:
                message(str(exc), True)

    app = W.QApplication([sys.argv[0]])
    app.setStyle("Fusion")
    palette = app.palette()
    for role, color in (
            (G.QPalette.Window, "#101b18"), (G.QPalette.WindowText, "#edf7f3"),
            (G.QPalette.Base, "#0c1513"), (G.QPalette.Text, "#e0eee9"),
            (G.QPalette.Button, "#192a25"), (G.QPalette.ButtonText, "#e0eee9"),
            (G.QPalette.Highlight, "#265a49"), (G.QPalette.HighlightedText, "#ffffff"),
            (G.QPalette.PlaceholderText, "#81988f")):
        palette.setColor(role, G.QColor(color))
    app.setPalette(palette)
    app.setStyleSheet("""
        QWidget {font:14px "Noto Sans"}
        #window {background:qlineargradient(x1:0,y1:0,x2:0,y2:1,
            stop:0 #0e201b, stop:0.28 #090f0e, stop:1 #090f0e)}
        QLabel {background:transparent; color:#a5bdb4}
        #brand {font-size:28px; font-weight:700; color:#f4fffb}
        #version {font-size:12px; font-weight:700; color:#69f4c5; background:#15392d;
            border:1px solid #29604d; border-radius:6px; padding:2px 6px}
        #divider {background:#304b41}
        #product {font-size:15px; color:#bdd3cb}
        #panel {background:#121e1b; border:1px solid #2b4039; border-radius:14px}
        #heading {font-size:17px; font-weight:600; color:#f1fbf7}
        #stats {background:qlineargradient(x1:0,y1:0,x2:1,y2:0,stop:0 #142f26,stop:1 #13251f);
            border:1px solid #28473b; border-radius:10px}
        #count {font-size:23px; color:#f0fff9; font-weight:600}
        #caption {font-size:12px; color:#acc4ba}
        #key {font-size:11px; color:#b8cec5; background:#14211d; padding:2px 6px;
            border:1px solid #2c4039; border-radius:5px}
        QPushButton {color:#dfefe9; font-size:13px; font-weight:500; background:#1b2b26;
            border:1px solid #334940; border-radius:8px; padding:6px 11px}
        QPushButton:hover {background:#233c33; border-color:#50816e}
        QPushButton:focus {border-color:#55edba}
        QPushButton:pressed {background:#12251e}
        QPushButton:disabled {color:#768b83; background:#14211d; border-color:#253830}
        #open, #build {font-size:14px; font-weight:600; padding:10px 17px; border-radius:9px}
        #build:enabled {color:#06251b; border-color:#71f6ca;
            background:qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #65f4c4,stop:1 #39dda6)}
        #build:enabled:hover {background:#83f9d2}
        #build:enabled:focus {border-color:white}
        #build:enabled:pressed {background:#27c993}
        QToolTip {background:#192b25; color:#edf7f3; border:1px solid #3b594e; padding:5px}
        QPlainTextEdit, QLineEdit, QTableWidget {font:15px monospace; background:#0c1513;
            color:#e1ede9; border:0; selection-background-color:#265a49; selection-color:white}
        QPlainTextEdit {border-top:1px solid #263932; border-bottom:1px solid #263932}
        QLineEdit {border:1px solid #354d44; padding:7px 11px; border-radius:8px}
        QLineEdit:hover {border-color:#527969}
        QLineEdit:focus {border-color:#55edba}
        QLineEdit:disabled {color:#81988f}
        QTabWidget::pane {border:0}
        QTabBar::tab {padding:13px 10px; color:#a5bdb4; font-size:13px; font-weight:600;
            border-bottom:2px solid transparent}
        QTabBar::tab:hover {color:#e6fff6; background:#172922}
        QTabBar::tab:selected {color:#55edba; border-color:#55edba}
        QTableWidget {font-size:14px; alternate-background-color:#0f1a17}
        #positions {border-bottom-left-radius:12px; border-bottom-right-radius:12px}
        QTableWidget::item {padding:0 5px; border-bottom:1px solid #1b2a25}
        #positions::item {padding:6px 0}
        QTableWidget::item:hover {background:#192f27}
        QTableWidget::item:selected {background:#215141; color:white}
        QHeaderView, QHeaderView::section {background:#1b2d27}
        QHeaderView::section {border:0; padding:6px 9px; color:#b5cdc3; font:600 12px "Noto Sans"}
        #positions QHeaderView::section:last {padding-left:4px}
        QSplitter::handle {background:transparent}
        QSplitter::handle:hover {background:#17372b; border-radius:7px}
        QScrollBar {background:#0c1513; border:0}
        QScrollBar:vertical {width:10px}
        QScrollBar:horizontal {height:10px}
        QScrollBar::handle {background:#385349; border-radius:4px; margin:1px;
            min-height:24px; min-width:24px}
        QScrollBar::handle:hover {background:#578b76}
        QScrollBar::add-page, QScrollBar::sub-page {background:transparent}
        QScrollBar::add-line, QScrollBar::sub-line {width:0; height:0}
    """)
    window = W.QWidget()
    window.setObjectName("window")
    window.job = None
    window.resize(1220, 790)
    window.setWindowTitle("Wid V7")
    window.setWindowIcon(icon("wid"))
    root = W.QVBoxLayout(window)
    root.setContentsMargins(22, 14, 22, 12)
    root.setSpacing(14)
    header = W.QHBoxLayout()
    header.setSpacing(10)
    header.addWidget(glyph("wid", 44))
    header.addWidget(label("Wid", "brand"))
    header.addWidget(label("V7", "version"), 0, C.Qt.AlignVCenter)
    divider = label("", "divider")
    divider.setFixedSize(1, 23)
    header.addSpacing(5)
    header.addWidget(divider)
    header.addSpacing(5)
    header.addWidget(label("LayeredRing", "product"))
    wave = Wave()
    wave.setFixedHeight(54)
    header.addWidget(wave, 1)
    open_file = button("Open QASM…", choose, "open", "Ctrl+O")
    open_file.setObjectName("open")
    run = button("Build polynomial", build, "play", "Ctrl+Return")
    run.setObjectName("build")
    W.QShortcut(G.QKeySequence("Ctrl+Enter"), window, activated=run.click)
    header.addWidget(open_file)
    header.addWidget(run)
    root.addLayout(header)

    split = W.QSplitter()
    split.setChildrenCollapsible(False)
    split.setHandleWidth(16)
    root.addWidget(split, 1)
    left, row = panel("OpenQASM", "code")
    example = button("Example", lambda: load(), "example")
    row.addWidget(example)
    editor = Editor()
    editor.setPlaceholderText("Paste OpenQASM 2 or 3 here")
    left.addWidget(editor, 1)
    entry = W.QHBoxLayout()
    entry.setSpacing(14)
    entry.setContentsMargins(18, 12, 14, 12)
    entry.addWidget(label("Basis input"))
    basis = W.QLineEdit(str(start))
    basis.setPlaceholderText("0")
    basis.setToolTip("Decimal, 0b binary or 0x hex. Qubit 0 is on the right.")
    entry.addWidget(basis)
    left.addLayout(entry)

    right, row = panel("Results", "pulse")
    grip = label("⋮")
    grip.setAlignment(C.Qt.AlignCenter)
    grip.setAttribute(C.Qt.WA_TransparentForMouseEvents)
    grip.setStyleSheet("color:#65877b; font-size:20px")
    handle = W.QVBoxLayout(split.handle(1))
    handle.setContentsMargins(0, 0, 0, 0)
    handle.addWidget(grip)
    copy = button("Copy", copy_result, "copy")
    save = button("Save…", save_result, "save", "Ctrl+S")
    row.addWidget(copy)
    row.addWidget(save)
    band = MetricBand()
    band.setObjectName("stats")
    stats = W.QHBoxLayout(band)
    stats.setContentsMargins(3, 10, 3, 10)
    stats.setSpacing(5)
    counts = []
    for name, symbol in (("Qubits", "qubits"), ("Layers", "layers"), ("Added swaps", "swaps"),
                         ("Hidden signs", "hidden"), ("Factors", "factors")):
        if counts:
            line = label("", "divider")
            line.setFixedSize(1, 39)
            stats.addWidget(line)
        block = W.QVBoxLayout()
        block.setSpacing(1)
        title = W.QHBoxLayout()
        title.setSpacing(5)
        title.addStretch()
        metric_icon = glyph(symbol, 16)
        metric_icon.setObjectName("metricIcon")
        title.addWidget(metric_icon)
        title.addWidget(label(name, "caption"))
        title.addStretch()
        block.addLayout(title)
        counts.append(label("–", "count"))
        block.addWidget(counts[-1], 0, C.Qt.AlignHCenter)
        stats.addLayout(block, 1)
    summary = W.QHBoxLayout()
    summary.setContentsMargins(14, 0, 14, 0)
    summary.addWidget(band)
    right.addLayout(summary)
    tabs = W.QTabWidget()
    tabs.setDocumentMode(True)
    tabs.tabBar().setDrawBase(False)
    tabs.tabBar().setExpanding(True)
    right.addWidget(tabs, 1)

    def result_table(headers, widget=W.QTableWidget):
        view = widget(0, len(headers))
        view.setHorizontalHeaderLabels(headers)
        view.setEditTriggers(W.QAbstractItemView.NoEditTriggers)
        view.setSelectionBehavior(W.QAbstractItemView.SelectRows)
        view.setAlternatingRowColors(True)
        view.setShowGrid(False)
        view.verticalHeader().hide()
        view.verticalHeader().setMinimumSectionSize(24)
        view.horizontalHeader().setMinimumSectionSize(60)
        view.horizontalHeader().setSectionResizeMode(W.QHeaderView.ResizeToContents)
        return view

    estimates = W.QWidget()
    candidate_view = W.QVBoxLayout(estimates)
    candidate_view.setContentsMargins(0, 0, 0, 0)
    candidate_view.setSpacing(0)
    amplitudes = result_table(_AMP_HEADERS, CandidateTable)
    amplitudes.horizontalHeader().setDefaultAlignment(C.Qt.AlignRight | C.Qt.AlignVCenter)
    amplitudes.horizontalHeaderItem(0).setTextAlignment(C.Qt.AlignCenter)
    amplitudes.horizontalHeaderItem(1).setTextAlignment(C.Qt.AlignCenter)
    amplitudes.setItemDelegateForColumn(1, BasisDigits(amplitudes))
    amplitudes.horizontalHeader().setSectionResizeMode(W.QHeaderView.Fixed)
    amplitudes.setWordWrap(False)
    candidate_view.addWidget(amplitudes, 1)
    note = label("Estimates for nearby basis addresses using one hidden assignment. "
                 "Qubit 0 is on the right.", "caption")
    note.setWordWrap(True)
    hint = W.QHBoxLayout()
    hint.setContentsMargins(16, 12, 16, 12)
    hint.setSpacing(8)
    hint.addWidget(glyph("info", 16, "#96baad"))
    hint.addWidget(note, 1)
    candidate_view.addLayout(hint)
    tabs.addTab(estimates, "Amplitude candidates")

    table = result_table(["Position", "Stored Walsh factor"])
    table.setObjectName("positions")
    table.verticalHeader().setMinimumSectionSize(42)
    table.verticalHeader().setSectionResizeMode(W.QHeaderView.ResizeToContents)
    table.horizontalHeader().setDefaultAlignment(C.Qt.AlignLeft | C.Qt.AlignVCenter)
    table.horizontalHeaderItem(0).setTextAlignment(C.Qt.AlignCenter)
    table.horizontalHeader().setSectionResizeMode(1, W.QHeaderView.Stretch)
    tabs.addTab(table, "Positions 1–16")
    expression = W.QWidget()
    formula = W.QVBoxLayout(expression)
    formula.setContentsMargins(0, 0, 0, 0)
    formula.setSpacing(0)
    result = Editor(True)
    result.setPlaceholderText("Build to see the signed polynomial")
    formula.addWidget(result, 1)
    legend = W.QHBoxLayout()
    legend.setContentsMargins(17, 13, 17, 13)
    for text, color in (("z   Output signs", mint), ("u   Hidden signs", violet)):
        item = label(text)
        item.setStyleSheet(f"color:{color}")
        legend.addWidget(item)
        legend.addSpacing(20)
    legend.addStretch()
    formula.addLayout(legend)
    tabs.addTab(expression, "Walsh polynomial")
    tabs.currentChanged.connect(update_view)
    split.setSizes([425, 635])

    footer = W.QHBoxLayout()
    footer.setSpacing(8)
    dot = label("")
    dot.setFixedSize(14, 14)
    footer.addWidget(dot)
    status = label("")
    status.setWordWrap(True)
    footer.addWidget(status, 1)
    for key, text in (("Ctrl+Enter", "to build"), ("Ctrl+S", "to save")):
        footer.addSpacing(6)
        footer.addWidget(label(key, "key"), 0, C.Qt.AlignVCenter)
        footer.addWidget(label(text, "caption"))
    root.addLayout(footer)
    editor.textChanged.connect(invalidate)
    basis.textChanged.connect(invalidate)
    invalidate()
    window.show()
    load(Path(filename) if filename else None)
    return app.exec_()


def main():
    parser = argparse.ArgumentParser(description="Print the uncontracted Wid V7 Walsh polynomial.")
    parser.add_argument("--gui", action="store_true", help="open the desktop editor")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--first16", action="store_true",
                        help="print the first 16 stored Walsh factors in position order")
    output.add_argument("--top16", "--amplitudes", action="store_true",
                        help="print candidate basis addresses, amplitudes and probabilities from top16_direct")
    parser.add_argument("circuit", nargs="?", help="OpenQASM 2 or 3 file, or - for stdin")
    parser.add_argument("--input", type=lambda s: int(s, 0), default=0, help="basis input (default 0)")
    args = parser.parse_args()
    try:
        if args.gui or args.circuit is None:
            return run_gui(args.circuit, args.input)
        source = sys.stdin.read() if args.circuit == "-" else Path(args.circuit).read_text(encoding="utf-8")
        ring = compile_qasm(source, args.input)
        if args.first16:
            print(_position_text(ring))
            return 0
        if args.top16:
            print(_amplitude_text(ring, ring.basis_amplitudes()))
            return 0
        poly = ring.read()
        print(f"LayeredRing  qubits={poly.n}  layers={ring.depth}  swaps={ring.swaps}  "
              f"hidden={poly.hidden}  factors={len(poly.factors)}")
        print(poly)
    except (OSError, ValueError, RuntimeError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
