"""Exact first events on finite rays through the closed atomic-center hull."""

from fractions import Fraction

from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    segment_is_free,
)


def _dot(first, second):
    return sum((a * b for a, b in zip(first, second, strict=True)), Fraction())


def along(origin: tuple, direction: tuple, distance: Fraction) -> tuple:
    """Return the exact point at the given signed ray parameter, in nm."""
    return point([a + distance * b for a, b in zip(origin, direction, strict=True)])


def hull_distance(model: Model, origin: tuple, direction: tuple) -> Fraction:
    """Return the first hull boundary along a nonzero ray starting in the hull."""
    if not contains(model.domain, origin):
        raise ValueError('The ray origin must be inside the closed hull')
    return min(
        (plane[3] - _dot(plane[:3], origin)) / slope
        for plane in domain_planes(model)
        if (slope := _dot(plane[:3], direction)) > 0
    )


def _compare_entry(left, right):
    # Compare b - sqrt(D) exactly. Square only quantities of known sign.
    b, disc = left
    c, other = right
    if b < c:
        return -_compare_entry(right, left)
    delta = b - c
    if delta == 0:
        return other - disc
    remainder = disc - other - delta**2
    if remainder < 0:
        return 1
    return 4 * delta**2 * other - remainder**2


def first_event(
    model: Model, origin: tuple, direction: tuple, limit: Fraction, *, bits: int = 64
) -> dict:
    """Return the first wall, free hull or range limit on an exact unit ray.

    Touching an expanded atom excludes the probe, including at the hull.
    Atom IDs include every exact tie. Only the output distance is rounded
    outwards, to an interval of width at most 2**(-bits) nm.
    """
    if _dot(direction, direction) != 1:
        raise ValueError('A wall ray requires a unit direction')
    if limit < 0 or not 1 <= bits <= 256:
        raise ValueError('Expected a nonnegative range and 1 to 256 distance bits')
    hull = hull_distance(model, origin, direction)
    stop = min(hull, limit)
    best = None
    hits, excluded = [], []
    for atom in model.atoms:
        offset = tuple(c - x for c, x in zip(atom.center, origin, strict=True))
        b = _dot(offset, direction)
        power = _dot(offset, offset) - (atom.radius + model.probe) ** 2
        if power <= 0:
            excluded.append(atom.source_id)
            continue
        disc = b * b - power
        if b <= 0 or disc < 0 or (b > stop and (b - stop) ** 2 > disc):
            continue
        candidate = (b, disc)
        comparison = -1 if best is None else _compare_entry(candidate, best)
        if comparison < 0:
            best, hits = candidate, [atom.source_id]
        elif comparison == 0:
            hits.append(atom.source_id)
    if excluded:
        return dict(kind='excluded', distance_nm=['0', '0'], atoms=sorted(excluded))
    if best is None:
        return dict(
            kind='hull' if hull <= limit else 'range',
            distance_nm=[str(stop)] * 2,
            atoms=[],
        )
    b, disc = best
    root = _sqrt(disc, bits)
    return dict(
        kind='wall',
        distance_nm=[str(max(0, b - root.upper)), str(min(stop, b - root.lower))],
        atoms=sorted(hits),
    )


def check_event(
    model: Model,
    origin: tuple,
    direction: tuple,
    event: dict,
    *,
    bits: int,
    limit: Fraction,
) -> None:
    """Independently check first-contact bounds by closest points on segments."""
    lo, hi = map(Fraction, event['distance_nm'])
    if not 0 <= lo <= hi <= limit or hi - lo > Fraction(1, 2**bits):
        raise ValueError('Invalid first-contact interval')
    if event['kind'] in ('hull', 'range'):
        end = along(origin, direction, hi)
        on_boundary = any(
            _dot(h[:3], end) == h[3] and _dot(h[:3], direction) > 0
            for h in domain_planes(model)
        )
        if (
            lo != hi
            or (event['kind'] == 'hull') != on_boundary
            or (not on_boundary and hi != limit)
        ):
            raise ValueError('Ray endpoint does not establish the reported event')
        if not segment_is_free(model, origin, end):
            raise ValueError('A free ray meets an expanded atom or leaves the hull')
        return
    if event['kind'] != 'wall':
        raise ValueError('The selected survey station is excluded')
    for atom in model.atoms:
        offset = tuple(c - x for c, x in zip(atom.center, origin, strict=True))
        projection = max(Fraction(), _dot(offset, direction))
        t = min(lo, projection)
        expanded2 = (atom.radius + model.probe) ** 2
        distance2 = _squared(along(origin, direction, t), atom.center)
        if distance2 < expanded2 or (distance2 == expanded2 and t < lo):
            raise ValueError('An expanded atom precedes the reported first wall')
        if atom.source_id in event['atoms']:
            t = min(hi, projection)
            if _squared(along(origin, direction, t), atom.center) > expanded2:
                raise ValueError('A reported wall atom misses the segment')
