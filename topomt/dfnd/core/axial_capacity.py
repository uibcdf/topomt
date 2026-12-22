"""Certify axial probe-capacity events for matching transverse atom rings."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise
from math import inf, nextafter

from .._channel_geometry import _compare_clearance
from ._homogeneous import planar_skeletons
from .probe_regions import _cap, along, dot, sub
from .region_volume import _root
from .section_partition import integer_plane


@dataclass(frozen=True)
class _Ring:
    parameter: F
    radius: F
    atom_indices: tuple[int, ...]


def _strictly_contained(atoms):
    """A strictly enclosed ball stays enclosed at every probe radius."""
    contained = set()
    by_radius = sorted(atoms.items(), key=lambda row: (-row[1][1], row[0]))
    outer = []
    for i, (center, radius) in by_radius:
        if any(
            bound > radius
            and dot(delta := sub(center, position), delta) < (bound - radius) ** 2
            for position, bound in outer
        ):
            contained.add(i)
        else:
            outer.append((center, radius))
    return contained


def _unique_transverse_maximum(polygon, sites, radius2):
    """Bound off-axis distance on every clipped transverse Voronoi cell."""
    if len(polygon) < 3:
        return False
    origin = (F(0),) * 3
    cuts = [
        [
            integer_plane(tuple(2 * v for v in sub(b, a)), dot(b, b) - dot(a, a))
            for b in sites
            if b != a
        ]
        for a in sites
    ]
    reaches_axis = False
    for a, (vertices, _) in zip(sites, planar_skeletons(polygon, cuts), strict=True):
        for p in vertices:
            delta = sub(p, a)
            d2 = dot(delta, delta)
            if d2 > radius2 or (d2 == radius2 and p != origin):
                return False
            if p == origin:
                reaches_axis = True
    return reaches_axis


def _rings(atoms, axis):
    start, end = axis
    vector = sub(end, start)
    length2 = dot(vector, vector)
    contained = _strictly_contained(atoms)
    levels = defaultdict(list)
    projection = set()
    for i, (center, radius) in atoms.items():
        delta = sub(center, start)
        t = dot(vector, delta) / length2
        p = sub(delta, tuple(t * x for x in vector))
        projection.add(p)
        if i not in contained:
            levels[t].append((i, p, radius))
    if len(levels) < 3 or min(levels) != 0 or max(levels) != 1:
        return None
    footprint = {p for _, p, _ in levels[F(0)]}
    distances = {dot(p, p) for p in footprint}
    if len(distances) != 1 or not (rho2 := distances.pop()):
        return None
    centers = sorted(footprint)
    rings = []
    for t, rows in sorted(levels.items()):
        radii = {r for _, _, r in rows}
        if len(radii) != 1 or {p for _, p, _ in rows} != footprint:
            return None
        rings.append(_Ring(t, radii.pop(), tuple(sorted(i for i, _, _ in rows))))
    if not _unique_transverse_maximum(_cap(projection, vector), centers, rho2):
        return None
    return rings, length2, rho2, sorted(contained), centers


def _at(ring, t, length2, rho2):
    return ring.radius, rho2 + length2 * (t - ring.parameter) ** 2


def _bounds(ring, low, high, length2, rho2):
    center = ring.parameter
    near = max(low - center, F(0), center - high)
    far = max(abs(low - center), abs(high - center))
    lo, _ = _root(rho2 + length2 * near**2)
    _, hi = _root(rho2 + length2 * far**2)
    return lo - ring.radius, hi - ring.radius


def _peak(a, b, length2, rho2):
    """Bisect the unique equal-clearance point between consecutive rings."""
    lo, hi = a.parameter, b.parameter
    for _ in range(96):
        mid = (lo + hi) / 2
        order = _compare_clearance(
            _at(a, mid, length2, rho2), _at(b, mid, length2, rho2)
        )
        if order > 0:
            lo = mid
        elif order < 0:
            hi = mid
        else:
            return mid, mid
    return lo, hi


def _axial_events(atoms, axis):
    support = _rings(atoms, axis)
    if support is None:
        return None, 'unsupported_transverse_rings'
    rings, length2, rho2, contained, transverse = support
    if any(
        _compare_clearance(
            _at(a, a.parameter, length2, rho2), _at(b, a.parameter, length2, rho2)
        )
        <= 0
        for a in rings
        for b in rings
        if a != b
    ):
        return None, 'inactive_transverse_ring'

    peaks = []
    for a, b in pairwise(rings):
        lo, hi = _peak(a, b, length2, rho2)
        peaks.append(
            dict(
                position=tuple(zip(along(*axis, lo), along(*axis, hi), strict=True)),
                witness=along(*axis, (lo + hi) / 2),
                capacity=_bounds(a, lo, hi, length2, rho2),
                atoms=sorted((*a.atom_indices, *b.atom_indices)),
            )
        )

    minima = [
        dict(
            position=along(*axis, r.parameter),
            capacity=_bounds(r, r.parameter, r.parameter, length2, rho2),
            atoms=list(r.atom_indices),
        )
        for r in rings
    ]
    return (peaks, minima, contained, transverse), None


def _probe_limits(bounds):
    """Choose received binary64 passing and failing radii around a certificate."""
    lo, hi = bounds
    low, high = float(lo), float(hi)
    return (
        low if F(low) < lo else nextafter(low, -inf),
        high if F(high) >= hi else nextafter(high, inf),
    )
