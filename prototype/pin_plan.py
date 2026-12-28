"""Feed WidV7's pin decisions into fixed-address contraction plans.

The planning pass models dense parity supports as binary spans. It uses
scaled complex tables for the prototype's norm correction. The second
pass uses the original integer coefficients and denominator. Only the
single-branch fallback applies the prototype's norm correction.
"""
from math import fsum, log, log1p
from time import monotonic


class UnsupportedPlan(Exception):
    """Use the regular reader for this factor layout."""


def _basis(masks):
    pivots = {}
    for m in masks:
        while m:
            k = m.bit_length()
            if k not in pivots:
                pivots[k] = m
                break
            m ^= pivots[k]
    return tuple(pivots.values())


def _coordinates(rows):
    # The extra pivot used when summing may share a leading bit with
    # another row. Track coordinates in the original table order.
    pivots = {}
    for j, m in enumerate(rows):
        coords = 1 << j
        while m.bit_length() in pivots:
            row, bits = pivots[m.bit_length()]
            coords ^= bits
            m ^= row
        pivots[m.bit_length()] = m, coords

    def index(m):
        i = 0
        while m:
            row, bit = pivots[m.bit_length()]
            m ^= row
            i ^= bit
        return i
    return index


def _spread(columns):
    """All XOR combinations, in binary index order."""
    values = [0]
    for col in columns:
        values.extend([v ^ col for v in values])
    return values


def _indices(rows, basis, omit=0):
    """Map each assignment of the new basis to its old table index."""
    index = _coordinates(basis)
    columns = [0] * len(basis)
    for j, m in enumerate(rows):
        coords = index(m & ~omit)
        while coords:
            bit = coords & -coords
            columns[bit.bit_length() - 1] |= 1 << j
            coords ^= bit
    return _spread(columns)


def _walsh(a):
    """In-place unnormalized Walsh transform, for either integer or complex tables."""
    stride = 1
    while stride < len(a):
        for start in range(0, len(a), stride * 2):
            for i in range(start, start + stride):
                x, y = a[i], a[i + stride]
                a[i], a[i + stride] = x + y, x - y
        stride *= 2
    return a


class _Table:
    """A factor with one consumer. Cache only at joins of different inputs."""

    def __init__(self, rows, visible):
        self.rows = rows
        self.visible = visible
        self.keep = False
        self.values = None
        self.log_ratio = 0.0

    def __iter__(self):
        return iter(self.rows)

    def __len__(self):
        return 1 << len(self.rows)

    def consume(self):
        a = self.values
        if not self.keep:
            self.values = None
        return a


def _join(rows, inputs):
    visible = 0
    for t in inputs:
        visible |= t.visible
    for t in inputs:
        # A change outside this child's scope may still require the parent
        # to rerun. If the scopes coincide they always rerun together.
        t.keep = t.visible != visible
    return _Table(rows, visible)


def _plan_signs(wid, index_type, hidden, leaves):
    index = index_type(hidden)
    for t in leaves:
        index.add(t)
    remaining = set(wid._bits(hidden))
    pinned = 0
    stages = []
    entries = 0
    while remaining:
        bit = min(remaining, key=index.cost)
        remaining.remove(bit)
        group = index.remove(bit)
        if not group:
            raise UnsupportedPlan
        # eval_word pins above 262144 terms only with at least three inputs.
        if len(group) > 2 and sum(len(t.rows) for t in group) > 18:
            pinned |= bit
            outputs = [_Table(_basis(m & ~bit for m in t), t.visible) for t in group]
            pivot = 0
        else:
            pivot = next(m for m in group[0] if m & bit)
            # Summation removes the odd half of the combined span.
            rows = _basis(m ^ pivot if m & bit else m for t in group for m in t)
            if len(rows) > 17:
                raise UnsupportedPlan
            outputs = [_join(rows, group)]
        for t in outputs:
            entries += len(t)
            if entries > 1 << 24:
                raise UnsupportedPlan
            index.add(t)
        stages.append((bit, pivot, group, outputs))
    return stages, pinned


def _plan_branch(wid, free, leaves, *, work_limit=None):
    """Use min-fill for the full sum and the cheaper degree order for estimates."""
    full = work_limit is not None
    groups = {bit: {} for bit in wid._bits(free)}
    scalars = []
    steps = []

    def add(t):
        if not t.rows:
            t.keep = True
            scalars.append(t)
        for u in t:
            groups[u][t] = None

    for t in leaves:
        add(t)
    work = 0
    while groups:
        neighbors = {u: {q for t in group for q in t} for u, group in groups.items()}
        def cost(u):
            ns = neighbors[u]
            # Count missing edges on the live frontier. A wider bucket
            # cannot be selected under the full-sum memory bound.
            if full:
                if len(ns) > 13:
                    return (float("inf"), len(ns), u)
                return sum(len(ns - neighbors[q]) for q in ns), len(ns), u
            return len(ns), u
        bit = min(groups, key=cost)
        inputs = list(groups[bit])
        other = sorted({u for t in inputs for u in t if u != bit})
        if not inputs or len(other) > (12 if full else 10):
            raise UnsupportedPlan
        work += len(inputs) << (1 + len(other))
        if full and work > work_limit:
            raise UnsupportedPlan
        for t in inputs:
            for u in t:
                del groups[u][t]
        del groups[bit]
        result = _join(other, inputs)
        add(result)
        steps.append((bit, inputs, result))
    return steps, scalars


def _project(wid, terms, mask, negative):
    d = {}
    for z, m in terms:
        wid._put(d, m & mask, -z if (m & negative).bit_count() & 1 else z)
    return d


def _scaled_table(wid, terms, rows, hidden, negative):
    d = _project(wid, terms, hidden, negative)
    if len(d) != 1 << len(rows):
        raise UnsupportedPlan
    index = _coordinates(rows)
    values = [0] * len(d)
    scale = 1 << max(max(z.a.bit_length(), z.c.bit_length()) for z in d.values())
    for m, z in d.items():
        values[index(m)] = complex(z.a / scale, z.c / scale)
    return _walsh(values)


def _restrict(source, dest, bit, negative):
    values = source.consume()
    flip = sum(1 << j for j, m in enumerate(source) if m & bit)
    indices = _indices(source, dest.rows, bit)
    # Parseval gives the same ratio in assignment space. If rank did not
    # drop the two restrictions are permutations of the same values.
    if len(source.rows) != len(dest.rows):
        pos = fsum(abs(values[i]) ** 2 for i in indices)
        neg = fsum(abs(values[i ^ flip]) ** 2 for i in indices)
        if not (pos and neg):
            raise UnsupportedPlan
        dest.log_ratio = log(pos) - log(neg)
    if negative:
        dest.values = [values[i ^ flip] for i in indices]
    else:
        dest.values = [values[i] for i in indices]


def _sum_sign(inputs, dest, pivot):
    # Use pivot as the low bit so the two terms for each sum are adjacent.
    # Every other row has the eliminated bit cleared.
    basis = (pivot,) + dest.rows
    acc = None
    for t in inputs:
        a = t.consume()
        indices = _indices(t, basis)
        if acc is None:
            acc = [a[i] for i in indices]
        else:
            acc = [z * a[i] for z, i in zip(acc, indices)]
    values = [x + y for x, y in zip(acc[::2], acc[1::2])]
    scale = max(map(abs, values))
    if not scale:
        raise UnsupportedPlan
    dest.values = [z / scale for z in values]


def _sum_branch(bit, inputs, dest):
    # A table is now indexed by individual free signs. Multiply the
    # smallest coefficients first to keep intermediate integers small.
    def weight(t):
        z = t.values[0]
        return max(z.a.bit_length(), z.c.bit_length())
    acc = None
    for t in sorted(inputs, key=weight):
        slots = {q: 1 << j for j, q in enumerate(t)}
        indices = _spread([slots.get(q, 0) for q in [bit] + dest.rows])
        a = t.consume()
        if acc is None:
            acc = [a[i] for i in indices]
        else:
            # Summing Hadamard pairs creates many exact zeros. Keep them
            # without allocating a fresh four-coefficient product for each.
            zero = type(acc[0])()
            acc = [z * a[i] if z and a[i] else zero for z, i in zip(acc, indices)]
    dest.values = [x + y if x and y else (x or y) for x, y in zip(acc[::2], acc[1::2])]


class FeedbackPlan:
    """Use proposed pins as cuts in the *same* polynomial as eval_word.

    Each cut becomes a temporary visible sign, so tables independent of it
    can be reused across branches. Add integer numerators before converting
    to an amplitude with the original normalization.
    """

    def __init__(self, evaluate, wid, mask, progress):
        cells = dict(zip(evaluate.__code__.co_freevars, evaluate.__closure__))
        self.wid, self.mask, self.progress = wid, mask, progress
        components = cells["components"].cell_contents
        self.free = wid._scope(b for bits, _ in components for b in bits) & ~mask
        self.factors = [f for _, terms in components for f in terms]
        self.factors.extend(cells["pure_z_factors"].cell_contents)
        self.leaves = []
        entries = 0
        for f in self.factors:
            scope = wid._scope(m for _, m in f)
            rows = list(wid._bits(scope & self.free))
            if len(rows) > 12:
                raise UnsupportedPlan
            entries += 1 << len(rows)
            if entries > 1 << 17:
                raise UnsupportedPlan
            self.leaves.append(_Table(rows, scope & ~self.free & ~1))
        # Bound total work even if no assignments can be pruned.
        self.steps, self.scalars = _plan_branch(wid, self.free, self.leaves,
                                               work_limit=(1 << 20) >> mask.bit_count())
        self.denom = cells["denom"].cell_contents
        self.power = cells["poly"].cell_contents.power - cells["unreferenced_u"].cell_contents
        self.previous = None

    def branch(self, negative, position, total):
        changed = None if self.previous is None else self.previous ^ negative
        self.previous = None
        next_update = 0
        for t, f in zip(self.leaves, self.factors):
            if changed is None or t.visible & changed:
                d = _project(self.wid, f, self.free, negative)
                if not d:
                    return self.wid._ZERO
                t.values = _walsh([d.get(m, self.wid._ZERO) for m in _spread(t.rows)])
        for j, (bit, inputs, dest) in enumerate(self.steps):
            if self.progress and monotonic() >= next_update:
                self.progress(j, len(self.steps), 0, position, total, "feedback")
                next_update = monotonic() + 0.25
            if changed is None or dest.visible & changed:
                _sum_branch(bit, inputs, dest)
        self.previous = negative
        return self.wid._multiply_scales([t.values[0] for t in self.scalars])

    def read(self, x, choices):
        num = self.wid._ZERO
        for j, negative in enumerate(choices, 1):
            num += self.branch((x << 1) | 1 | negative, j, len(choices))
        return self.wid._z_to_complex(num, self.denom, self.power)


class PinPlan:
    def __init__(self, evaluate, wid, index_type, progress):
        cells = dict(zip(evaluate.__code__.co_freevars, evaluate.__closure__))
        self.wid = wid
        self.progress = progress
        self.previous = None
        components = cells["components"].cell_contents
        if len(components) != 1 or cells["z8_eligible"].cell_contents:
            raise UnsupportedPlan
        bits, terms = components[0]
        self.hidden = wid._scope(bits)
        visible = cells["visible_mask"].cell_contents & ~1
        self.inputs = []
        for factor in terms:
            masks = {m & self.hidden for _, m in factor}
            rows = _basis(masks)
            if len(masks) != 1 << len(rows) or any(z.b or z.d for z, _ in factor):
                raise UnsupportedPlan
            self.inputs.append(_Table(rows, wid._scope(m for _, m in factor) & visible))
        self.stages, self.pinned = _plan_signs(wid, index_type, self.hidden, self.inputs)
        if not self.pinned:
            raise UnsupportedPlan
        self.fixed = self.pinned & cells["u_base"].cell_contents
        self.free = self.hidden ^ self.pinned
        self.factors = list(terms) + cells["pure_z_factors"].cell_contents
        self.leaves = []
        for factor in self.factors:
            scope = wid._scope(m for _, m in factor)
            rows = list(wid._bits(scope & self.free))
            if len(rows) > 11:
                raise UnsupportedPlan
            self.leaves.append(_Table(rows, scope & visible))
        self.branch, self.scalars = _plan_branch(wid, self.free, self.leaves)
        self.denom = cells["denom"].cell_contents
        self.power = cells["poly"].cell_contents.power - cells["unreferenced_u"].cell_contents

    def read(self, x):
        changed = None if self.previous is None else (self.previous ^ x) << 1
        self.previous = None
        negative = (x << 1) | 1
        next_update = pins = correction = 0
        total = len(self.stages)
        for t, factor in zip(self.inputs, self.factors):
            if changed is None or t.visible & changed:
                t.values = _scaled_table(self.wid, factor, t.rows, self.hidden, negative)
        for j, (bit, pivot, inputs, outputs) in enumerate(self.stages):
            if self.progress and monotonic() >= next_update:
                self.progress(j, total, pins)
                next_update = monotonic() + 0.25
            if pivot:
                if changed is None or outputs[0].visible & changed:
                    _sum_sign(inputs, outputs[0], pivot)
            else:
                pins += 1
                for src, dst in zip(inputs, outputs):
                    if changed is None or src.visible & changed:
                        _restrict(src, dst, bit, self.fixed & bit)
                if abs(fsum(t.log_ratio for t in outputs)) < -log1p(-1e-7):
                    correction += 1

        # Only this pass contributes coefficients to the reported amplitude.
        for t, factor in zip(self.leaves, self.factors):
            if changed is None or t.visible & changed:
                d = _project(self.wid, factor, self.free, negative | self.fixed)
                t.values = _walsh([d.get(m, self.wid._ZERO) for m in _spread(t.rows)])
        for j, (bit, inputs, dest) in enumerate(self.branch):
            if self.progress and (j == 0 or monotonic() >= next_update):
                self.progress(total, total, pins, j, len(self.branch), "branch")
                next_update = monotonic() + 0.25
            if changed is None or dest.visible & changed:
                _sum_branch(bit, inputs, dest)
        product = self.wid._multiply_scales([t.values[0] for t in self.scalars])
        amp = self.wid._z_to_complex(product, self.denom, self.power - correction)
        self.previous = x
        return amp, dict(pins=pins, forced=0, conflicts=0, changes=[], branch_signs=len(self.branch))
