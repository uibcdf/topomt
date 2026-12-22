"""Isolate exposed critical points of expanded balls on a finite separator."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, pairwise
from math import isqrt

from .probe_regions import along, cross, dot, sub
from .region_volume import _root


def _sign(x):
    return (x > 0) - (x < 0)


def _surd_sign(base, factor, square):
    """Return the exact sign of base + factor * sqrt(square)."""
    if not factor or not square:
        return _sign(base)
    if not base or _sign(base) == _sign(factor):
        return _sign(factor)
    return _sign(base) * _sign(base**2 - factor**2 * square)


def _surd_key(base, factor, square):
    """Canonicalize a rational or a real quadratic number."""
    magnitude = factor**2 * square
    numerator = isqrt(magnitude.numerator)
    denominator = isqrt(magnitude.denominator)
    if numerator**2 == magnitude.numerator and denominator**2 == magnitude.denominator:
        return base + _sign(factor) * F(numerator, denominator), 0, F(0)
    return base, _sign(factor), magnitude


def _interval(key):
    base, sign, square = key
    if not sign:
        return base, base
    a, b = _root(square)
    return (base + a, base + b) if sign > 0 else (base - b, base - a)


@dataclass(frozen=True)
class _Point:
    base: tuple
    direction: tuple = (0, 0, 0)
    square: F = F(0)

    def plane_sign(self, normal, offset=0):
        return _surd_sign(
            dot(normal, self.base) - offset, dot(normal, self.direction), self.square
        )

    def power_sign(self, center, radius2):
        radial = sub(self.base, center)
        return _surd_sign(
            dot(radial, radial)
            + dot(self.direction, self.direction) * self.square
            - radius2,
            2 * dot(radial, self.direction),
            self.square,
        )

    def key(self):
        return tuple(
            _surd_key(x, v, self.square)
            for x, v in zip(self.base, self.direction, strict=True)
        )


@dataclass(frozen=True)
class _Disk:
    source: int
    center: tuple
    radius2: F


def _disks(atoms, plane, window):
    m, offset = plane
    m2 = dot(m, m)
    for source, center, radius2 in atoms:
        distance = (dot(center, m) - offset) / m2
        radius2 -= distance**2 * m2
        if radius2 < 0:
            continue
        projected = tuple(x - distance * i for x, i in zip(center, m, strict=True))
        if all(
            max(low - (level := dot(projected, axis)), F(0), level - high) ** 2
            <= radius2 * tangent2
            for axis, tangent2, low, high in window
        ):
            yield _Disk(source, projected, radius2)


def _roots(base, direction, square):
    if square >= 0:
        yield _Point(base, direction, square)
    if square > 0:
        yield _Point(base, tuple(-v for v in direction), square)


def _pair_contacts(a, b, normal):
    d = sub(b.center, a.center)
    d2 = dot(d, d)
    if not d2:
        return
    t = (d2 + a.radius2 - b.radius2) / (2 * d2)
    v = cross(normal, d)
    yield from _roots(
        along(a.center, b.center, t), v, (a.radius2 - t**2 * d2) / dot(v, v)
    )


def _hull_contacts(disk, a, b):
    v, radial = sub(b, a), sub(a, disk.center)
    v2 = dot(v, v)
    t = -dot(radial, v) / v2
    base = along(a, b, t)
    arm = sub(base, disk.center)
    square = (disk.radius2 - dot(arm, arm)) / v2
    for p in _roots(base, v, square):
        if p.plane_sign(v, dot(a, v)) >= 0 >= p.plane_sign(v, dot(b, v)):
            yield p


def _candidates(disks, polygon, m, up):
    for vertex in polygon:
        yield 'hull_vertex', _Point(vertex)
    for disk in disks:
        for p in _roots(disk.center, up, disk.radius2 / dot(up, up)):
            yield 'sphere_extremum', p
        for a, b in pairwise(polygon + polygon[:1]):
            for p in _hull_contacts(disk, a, b):
                yield 'hull_contact', p
    for a, b in combinations(disks, 2):
        for p in _pair_contacts(a, b, m):
            yield 'sphere_contact', p


def _aperture_change(point, limiting, up, across, on_hull):
    if on_hull or len(limiting) != 2:
        return None
    a, b = limiting
    sa, sb = (point.plane_sign(across, dot(d.center, across)) for d in (a, b))
    if sa * sb != -1:
        return None
    if sa > 0:
        a, b = b, a
    # The two transverse boundary slopes are -power_z/power_t.
    # Their ordering at contact determines on which side a gap opens.
    difference = sub(a.center, b.center)
    du, dt = dot(difference, up), dot(difference, across)
    normal = tuple(dt * u - du * v for u, v in zip(up, across, strict=True))
    determinant = point.plane_sign(normal, dot(normal, a.center))
    return {1: 'opens', -1: 'closes'}.get(determinant)


def _exposed_candidates(atoms, polygon, hull, plane, n, low, high):
    m, _ = plane
    up = tuple(F(i) - F(dot(n, m), dot(m, m)) * j for i, j in zip(n, m, strict=True))
    across = cross(m, n)
    width = [dot(p, across) for p in polygon]
    window = (
        (n, dot(up, up), low, high),
        (across, dot(across, across), min(width), max(width)),
    )
    disks = list(_disks(atoms, plane, window))
    emitted, rejected = {}, set()
    for kind, point in _candidates(disks, polygon, m, up):
        if not point.plane_sign(n, low) >= 0 >= point.plane_sign(n, high):
            continue
        key = point.key()
        if key in rejected:
            continue
        if key not in emitted:
            sides = [point.plane_sign(v, d) for v, d in hull]
            if any(s > 0 for s in sides):
                rejected.add(key)
                continue
            signed = [(point.power_sign(d.center, d.radius2), d) for d in disks]
            occluded = any(s < 0 for s, _ in signed)
            if occluded and kind != 'hull_vertex':
                rejected.add(key)
                continue
            limiting = [d for s, d in signed if s == 0]
            on_hull = 0 in sides
            level = _surd_key(dot(n, point.base), dot(n, point.direction), point.square)
            contact = dict(
                kinds=[],
                position_interval_nm=[list(map(str, _interval(x))) for x in key],
                atom_indices=sorted(d.source for d in limiting),
                on_hull=on_hull,
                occluded=occluded,
                aperture_change=(
                    None
                    if occluded
                    else _aperture_change(point, limiting, up, across, on_hull)
                ),
            )
            emitted[key] = level, contact
        kinds = emitted[key][1]['kinds']
        if kind not in kinds:
            kinds.append(kind)
    return emitted.values()


def _separator_schedule(atoms, polygon, hull, plane, n, low, high):
    """Group exact ties and retain any height order unresolved by the bounds."""
    boundary = {'lower': [], 'upper': []}
    by_level = {}
    for level, contact in _exposed_candidates(
        atoms, polygon, hull, plane, n, low, high
    ):
        if level == (low, 0, 0):
            boundary['lower'].append(contact)
        elif level == (high, 0, 0):
            boundary['upper'].append(contact)
        else:
            by_level.setdefault(level, []).append(contact)
    groups = []
    for level, contacts in sorted(
        by_level.items(), key=lambda item: _interval(item[0])
    ):
        a, b = _interval(level)
        if groups and a <= groups[-1][1]:
            start, end, by_height = groups[-1]
            groups[-1] = start, max(b, end), by_height + [contacts]
        else:
            groups.append((a, b, [contacts]))
    return boundary, groups
