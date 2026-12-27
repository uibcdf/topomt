"""Clip a pose union and its intersections in exact rational nm coordinates."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import ceil, floor, isqrt

from .beach import _distance2
from .probe_regions import cross, dot, height, sub
from .region_volume import _edge_flux, _facets
from .region_walls import _cuts_sphere
from .section_partition import _clipped_solid, _hull, integer_plane, opposite


@dataclass(frozen=True)
class _Ball:
    center: tuple[F, ...]
    radius: F


@dataclass(frozen=True)
class _Bounds:
    lower: F
    upper: F

    def __post_init__(self):
        if self.upper < self.lower:
            raise ArithmeticError('Inconsistent pose volume bounds')

    def __add__(self, other):
        return _Bounds(self.lower + other.lower, self.upper + other.upper)

    def __sub__(self, other):
        return _Bounds(self.lower - other.upper, self.upper - other.lower)

    def clip(self, lower, upper):
        return _Bounds(max(self.lower, lower), min(self.upper, upper))


_ZERO = _Bounds(F(0), F(0))


def _box_planes(low, high):
    for k in range(3):
        normal = tuple(int(i == k) for i in range(3))
        yield opposite(integer_plane(normal, low[k]))
        yield integer_plane(normal, high[k])


def _domain(network, atlas, window):
    """Convert hull offsets from the DFND lattice to the participant frame."""
    planes, _ = _hull(network, atlas)
    result = [integer_plane(n, F(b, atlas.scale)) for n, b in planes]
    if window is not None:
        result.extend(_box_planes(*window))
    return result


def _cube(ball):
    lo = tuple(v - ball.radius for v in ball.center)
    hi = tuple(v + ball.radius for v in ball.center)
    vertices = set(product(*zip(lo, hi, strict=True)))
    return vertices, list(_facets(vertices, _box_planes(lo, hi)))


def _clip(cell, planes):
    vertices, facets = cell
    if not vertices:
        return cell
    cuts = [p for p in planes if any(height(p, x) > 0 for x in vertices)]
    return _clipped_solid(facets, cuts) if cuts else cell


def _size(cell):
    """Signed pyramids from outward facet rings, including off-origin solids."""
    total = F(0)
    for _, face in cell[1]:
        for p, q in pairwise(face[1:]):
            total += dot(face[0], cross(p, q))
    if cell[0] and total <= 0:
        raise ArithmeticError('Invalid clipped pose cell')
    return total / 6


def _inside(cell, ball):
    """Subtract the DFND exterior flux from exact polyhedron volume."""
    vertices, facets = cell
    if (
        not vertices
        or not ball.radius
        or not _cuts_sphere(ball.center, ball.radius**2, vertices, facets)
    ):
        return _ZERO
    size = _size(cell)
    lower = upper = size
    for (normal, _), face in facets:
        ring = [sub(v, ball.center) for v in face]
        for a, b in pairwise(ring + ring[:1]):
            for _, lo, hi in _edge_flux(a, b, normal, ball.radius):
                lower -= hi
                upper -= lo
    return _Bounds(lower, upper).clip(F(0), size)


def _greater_power(a, b):
    """Return the half-space where power relative to a is at least that to b."""
    offset = (
        dot(a.center, a.center) - a.radius**2 - dot(b.center, b.center) + b.radius**2
    )
    return integer_plane(tuple(2 * x for x in sub(a.center, b.center)), offset)


def _partition(cell, balls, *, maximum):
    """Cover a solid once, checking both orientations of the radical planes."""
    size = F(0)
    for a in balls:
        planes = (_greater_power(a, b) for b in balls if b is not a)
        part = _clip(cell, planes if maximum else map(opposite, planes))
        if part[0]:
            size += _size(part)
            yield part, a
    if size != _size(cell):
        raise ArithmeticError('Power cells do not partition the pose piece')


def _intersection(cell, balls):
    # The largest power must be nonpositive for a joint hit. At a common
    # center only the smallest radius constrains the intersection.
    distinct: dict[tuple[F, ...], _Ball] = {}
    for a in balls:
        if not a.radius:
            return _ZERO
        if a.center not in distinct or a.radius < distinct[a.center].radius:
            distinct[a.center] = a
    sites = tuple(distinct.values())
    if any(
        _distance2(a.center, b.center) >= (a.radius + b.radius) ** 2
        for a, b in combinations(sites, 2)
    ):
        return _ZERO
    return sum(
        (_inside(part, a) for part, a in _partition(cell, sites, maximum=True)), _ZERO
    )


def _lens(cell, ball, other, total):
    d2 = _distance2(ball.center, other.center)
    if d2 >= (ball.radius + other.radius) ** 2:
        return _ZERO
    if d2 <= (ball.radius - other.radius) ** 2:
        return total if other.radius >= ball.radius else _inside(cell, other)
    return _intersection(cell, (ball, other)).clip(F(0), total.upper)


def _steric_split(cell, ball, total, atlas, atoms):
    """Separate clashes from the remaining pose volume on this piece."""
    # The expanded atlas only provides a conservative spatial index.
    # Clashes use unexpanded radii and every reference atom, including dry ones.
    radius = ball.radius * atlas.scale + isqrt(atlas._largest_weight)
    lo = tuple(floor(x * atlas.scale - radius) for x in ball.center)
    hi = tuple(ceil(x * atlas.scale + radius) for x in ball.center)
    sites = []
    for i in atlas._box_sites(lo, hi):
        a = atoms[i]
        d2 = _distance2(ball.center, a.center)
        if a.radius >= ball.radius and d2 <= (a.radius - ball.radius) ** 2:
            return total, _ZERO
        if d2 < (ball.radius + a.radius) ** 2:
            sites.append(a)
    if not sites:
        return _ZERO, total
    if len(sites) == 1:
        clash = _lens(cell, ball, sites[0], total)
    else:
        # Minimum receptor power assigns each clash to a single site.
        clash = sum(
            (
                _intersection(part, (ball, a))
                for part, a in _partition(cell, sites, maximum=False)
            ),
            _ZERO,
        ).clip(F(0), total.upper)
    return clash, (total - clash).clip(F(0), total.upper)


def _pose_pieces(pose, planes):
    """Integrate each pose power cell once, then clip to the reporting domain."""
    distinct: dict[tuple[F, ...], _Ball] = {}
    for a in pose:
        if a.center not in distinct or a.radius > distinct[a.center].radius:
            distinct[a.center] = a
    for a in distinct.values():
        # Outside an overlapping pose ball its power cannot win inside a.
        cuts = (
            _greater_power(b, a)
            for b in distinct.values()
            if b is not a
            and _distance2(a.center, b.center) < (a.radius + b.radius) ** 2
        )
        raw = _clip(_cube(a), cuts)
        full = _inside(raw, a)
        if not full.upper:
            continue
        cell = _clip(raw, planes)
        inside = full if cell is raw else _inside(cell, a)
        outside = _ZERO if cell is raw else (full - inside).clip(F(0), full.upper)
        yield a, cell, full, outside, inside
