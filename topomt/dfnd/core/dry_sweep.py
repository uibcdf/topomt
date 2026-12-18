"""Enclose probe-body unions on a disjoint partition of a solid cell."""

from fractions import Fraction as F
from math import ceil, floor, prod

from .beach import _distance2
from .body_sweep import _leaves
from .probe_regions import cross, dot, sub
from .shore_reach import _GRID

# Round only the fractions of cut leaves, outward before summing.
_ONE = 1 << 48


def _fraction(values):
    """Fraction of a tetrahedron with strictly negative affine interpolant."""
    negative = [-x for x in values if x < 0]
    positive = [x for x in values if x >= 0]
    if not negative or not positive:
        return F(bool(negative))
    if len(negative) == 1:
        a = negative[0]
        return prod(F(a, a + c) for c in positive)
    if len(positive) == 1:
        c = positive[0]
        return 1 - prod(F(c, a + c) for a in negative)
    # Two negative corners give a prism, split along its edge crossings.
    a, b = negative
    c, d = positive
    ac, ad = F(a, a + c), F(a, a + d)
    bc, bd = F(b, b + c), F(b, b + d)
    return ac * ad + (1 - ac) * bc * ad + (1 - ad) * bc * bd


def _minorant(points, center, hull, outside2):
    """Bound distance squared minus radius squared from below on the leaf."""
    # Seek a useful direction near the centroid. The final support test
    # works for any vector, including a poor approximation to the residual.
    n = sub(center, min(hull, key=lambda x: _distance2(x, center)))
    for _ in range(3):
        residual = sub(center, max(hull, key=lambda x: dot(n, x)))
        edge = sub(residual, n)
        step = -dot(n, edge)
        if step <= 0:
            break
        size = dot(edge, edge)
        n = tuple(x + y * min(step, size) // size for x, y in zip(n, edge))
    offset = 2 * max(dot(n, x) for x in hull) + dot(n, n) + outside2
    return tuple(2 * dot(n, p) - offset for p in points)


def _cut(points, center, state, inside2, outside2):
    """Bound one group's fraction and retain its necessary affine condition."""
    if state is True:
        return _ONE, _ONE, None
    if not state:
        return 0, 0, None
    best = None
    outer = None
    pending = list(state)
    while pending:
        cloud = pending.pop()
        for x in cloud.inner:
            trial = (_distance2(x, center), x)
            if best is None or trial < best:
                best = trial
        if cloud.children:
            pending.extend(cloud.children)
        else:
            field = _minorant(points, center, cloud.outer, outside2)
            outer = field if outer is None else tuple(map(min, outer, field))
    if outer is None:
        raise ArithmeticError('Missing DFND source enclosure')
    # A single admissible center suffices. Convexity makes the interpolated
    # distance squared an upper bound even between the four vertices.
    lo = 0
    if best is not None:
        inner = [_distance2(p, best[1]) - inside2 for p in points]
        lo = floor(_ONE * _fraction(inner))
    hi = ceil(_ONE * _fraction(outer))
    if hi < lo:
        raise ArithmeticError('Inconsistent DFND sweep bounds')
    return lo, hi, outer


def _union(cuts):
    """Intersect the sum bound with a common necessary affine condition."""
    active = [c for c in cuts if c[1]]
    if not active:
        return 0, 0
    if len(active) == 1:
        return active[0][:2]
    lo = max(c[0] for c in active)
    if lo == _ONE:
        return _ONE, _ONE
    field = tuple(map(min, *(c[2] for c in active)))
    hi = min(sum(c[1] for c in active), ceil(_ONE * _fraction(field)))
    if hi < lo:
        raise ArithmeticError('Inconsistent DFND union bounds')
    return lo, hi


def _breakdown(cuts, union, *, by_owner):
    """Compare each group with the union of all remaining sources."""
    # For a shore query the final group pools the nonincident carriers.
    count = len(cuts) if by_owner else len(cuts) - 1
    shared_lo = shared_hi = 0
    for i in range(count):
        lo, hi, _ = cuts[i]
        if not hi and by_owner:
            yield (0, 0), (0, 0), (0, 0)
            continue
        a, b = _union(cuts[:i] + cuts[i + 1 :])
        overlap = max(0, lo + a - union[1]), min(hi, b, hi + b - union[0])
        if not by_owner:
            yield (lo, hi), (a, b), overlap
            continue
        # Exclusive = union minus the other owners = own minus shared.
        exclusive = (
            max(0, union[0] - b, lo - overlap[1]),
            min(union[1] - a, hi - overlap[0]),
        )
        yield (lo, hi), exclusive, overlap
        shared_lo = max(shared_lo, overlap[0])
        shared_hi += overlap[1]
    if by_owner:
        # Each multiply covered point appears in at least two owners'
        # overlaps. Half the sum is an upper bound, even for triple hits.
        yield ((shared_lo, min(union[1], (shared_hi + 1) // 2)),)


def _integrate_cell(vertices, radius, groups, depth, *, by_owner=False):
    """Bound one union, with either shore or distinct-owner accounting."""
    a, b, c, d = vertices
    volume = F(abs(dot(sub(b, a), cross(sub(c, a), sub(d, a)))), 6)
    if not volume:
        raise ValueError('Expected a full-dimensional DFND cell')
    inside2 = max(0, floor(radius * _GRID) - 2) ** 2
    outside2 = (ceil(radius * _GRID) + 2) ** 2
    if by_owner:
        names = ('swept', 'exclusive', 'overlap')
        count = 2 + len(names) * len(groups)
    else:
        names = ('local', 'remote', 'overlap')
        count = 1 + len(names) * (len(groups) - 1)
    totals = [[0, 0] for _ in range(count)]
    leaves = 0
    for points, left, states in _leaves(vertices, radius, groups, depth):
        leaves += 1
        center = tuple(sum(axis) // 4 for axis in zip(*points))
        cuts = [_cut(points, center, s, inside2, outside2) for s in states]
        union = _union(cuts)
        measures = [union]
        for values in _breakdown(cuts, union, by_owner=by_owner):
            measures.extend(values)
        for counts, (lo, hi) in zip(totals, measures, strict=True):
            if hi < lo:
                raise ArithmeticError('Inconsistent DFND overlap bounds')
            counts[0] += lo << left
            counts[1] += hi << left
    unit = volume / (_ONE << depth)
    bounds = [(unit * lo, unit * hi) for lo, hi in totals]
    extra = {'overlap': bounds.pop()} if by_owner else {}
    return dict(
        **extra,
        leaves=leaves,
        total=(volume, volume),
        union=bounds[0],
        by_group=[
            dict(zip(names, bounds[i : i + 3], strict=True))
            for i in range(1, len(bounds), 3)
        ],
    )
