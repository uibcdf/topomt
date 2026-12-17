"""Bound free carrier support and sample exclusive sections of a three-arm cut."""

from collections.abc import Callable
from fractions import Fraction as F
from functools import partial

from devtools.benchlab.crossing_area import _outside
from devtools.benchlab.junction_profiles import _integral
from devtools.benchlab.probe_access_volumes import _clip, _sum
from devtools.benchlab.slab_exits import SlabExits, _plane
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.power_contracts import _box_planes, bounding_box
from devtools.reference_validator.verify._interval import _exact, _Interval, _outward
from devtools.reference_validator.verify.geometry import volume
from topomt.dfnd.core.probe_regions import ProbeAtlas, dot, sub


def free_bounds(atlas: ProbeAtlas, ids: tuple) -> tuple:
    """Bound the infimum and supremum on each axis of a single free piece, in nm.

    A free slice of a power cell has a free vertex on that slice by
    convexity of squared distance. All vertex pairs include every cell
    edge. The extra chords lie inside the same convex power cell.
    """
    support = atlas.support(ids)
    if len(support.pieces) != 1:
        raise ValueError('Expected one free region per selected tetrahedron')
    # Two blocked ends have no free chord. Two free ends already
    # enclose all projections along that chord, even across a gap.
    points = [tuple(_exact(F(x, atlas.scale)) for x in p) for p in support.labels]
    for i, vertices in support.cells.items():
        blocked = set(vertices) - support.labels.keys()
        for a in set(vertices) - blocked:
            delta = sub(a, atlas.xyz[i])
            for b in blocked:
                edge = sub(b, a)
                size = dot(edge, edge)
                base = dot(delta, edge)
                cut2 = base**2 + size * (atlas.weights[i] - dot(delta, delta))
                ((_, end),) = _outside(base, base + size, cut2)
                t = (end - _exact(base)) / _exact(size)
                points.append(
                    tuple(
                        _exact(F(x, atlas.scale)) + _exact(F(dx, atlas.scale)) * t
                        for x, dx in zip(a, edge, strict=True)
                    )
                )
    result = []
    for axis in zip(*points, strict=True):
        low = _Interval(min(x.lower for x in axis), min(x.upper for x in axis))
        high = _Interval(max(x.lower for x in axis), max(x.upper for x in axis))
        result.append((_outward(low, 96), _outward(high, 96)))
    return tuple(result)


def directions(center: tuple, terminals: dict) -> dict | None:
    """Choose distinct signed coordinate axes or withhold the whole reconstruction."""
    axes = {}
    for key, p in terminals.items():
        vector = sub(p, center)
        span = max(map(abs, vector))
        dominant = [i for i, x in enumerate(vector) if abs(x) == span]
        if not span or len(dominant) != 1:
            return None
        axes[key] = tuple((1 if x > 0 else -1) if abs(x) == span else 0 for x in vector)
    return axes if len(axes) == len(set(axes.values())) == 3 else None


def first_pair(
    start: F, spacing: F, other: F, opening: F, pieces: Callable[[F], int]
) -> dict:
    """Find the first two consecutive single sections strictly between signed bounds."""
    if spacing <= 0:
        raise ValueError('Expected positive plane spacing')
    # Skip all planes that touch the conservative bound of another region.
    k = max(1, (other - start) // spacing + 1)
    samples = []
    previous = None
    while (h := start + k * spacing) < opening:
        count = pieces(h)
        samples.append(dict(level_nm=str(h), pieces=count))
        if count == 1 and previous is not None:
            return dict(gate_nm=str(previous), samples=samples)
        previous = h if count == 1 else None
        k += 1
    return dict(gate_nm=None, samples=samples)


def compare_boxes(a: Box, b: Box, measure: Callable[[Box], _Interval]) -> _Interval:
    """Bound the symmetric difference in free volume, retaining uncertainty."""
    if a == b:
        return _exact(0)
    low = point(list(map(max, a.lower, b.lower)))
    high = point(list(map(min, a.upper, b.upper)))
    overlap = _exact(0)
    if all(x < y for x, y in zip(low, high, strict=True)):
        overlap = measure(Box(low, high))
    difference = measure(a) + measure(b) - _exact(2) * overlap
    return difference.clip(F(0), difference.upper)


def volume_nm3(slab: SlabExits, box: Box) -> _Interval:
    """Integrate a dyadic enclosure and charge the entire rounding shell as error."""

    def bound(p, upper):
        values = [_outward(_exact(t), 56) for t in p]
        return point([v.upper if upper else v.lower for v in values])

    outer = Box(bound(box.lower, False), bound(box.upper, True))
    planes = [(p[:3], p[3] * slab.atlas.scale) for p in _box_planes(outer)]
    # SlabExits discarded only cells proved to have zero free volume.
    total = _sum(
        _integral(
            _clip(raw, planes), slab.atlas.scale, slab.model.atoms[i], slab.model.probe
        )[1]
        for i, raw in slab.cells.items()
    )
    shell = volume(outer) - volume(box)
    return _Interval(max(F(0), total.lower - shell), total.upper)


def reconstruction(slab: SlabExits, gates: dict) -> tuple[Box | None, dict]:
    """Locate all original outlets in each outward cap and in the central remainder."""
    bounds = bounding_box(slab.model)
    low, high = list(bounds.lower), list(bounds.upper)
    cuts = []
    caps = {}
    for key, row in gates.items():
        if row['gate_nm'] is None:
            return None, dict(status='missing_pair')
        n = row['normal']
        h = F(row['gate_nm'])
        i = next(i for i, x in enumerate(n) if x)
        if n[i] > 0:
            high[i] = h
        else:
            low[i] = -h
        cuts.append(_plane(n, h * slab.atlas.scale))
        cap = _plane(tuple(-x for x in n), -h * slab.atlas.scale)
        caps[key] = [
            r['openings'] for r in slab._spatial({}, [cap], outlets=True)['parts']
        ]
    inside = [r['openings'] for r in slab._spatial({}, cuts, outlets=True)['parts']]
    valid = inside == [[]] and all(parts == [[k]] for k, parts in caps.items())
    box = Box(point(low), point(high)) if valid else None
    return box, dict(
        status='connected' if valid else 'unresolved', caps=caps, inside=inside
    )


def scan(
    center: tuple,
    spacing: F,
    axes: dict,
    arms: dict,
    bounds: dict,
    tips: dict,
    sections: Callable,
) -> dict:
    """Sample arm-exclusive sections, avoiding the held-out axis landmarks."""
    gates = {}
    for key, n in axes.items():
        i = next(i for i, x in enumerate(n) if x)
        other = max(
            bounds[j][i][1].upper if n[i] > 0 else -bounds[j][i][0].lower
            for j in bounds.keys() - arms[key]
        )
        opening = min(dot(p, n) for p in tips[key])
        pair = first_pair(dot(center, n), spacing, other, opening, partial(sections, n))
        gates[key] = dict(
            normal=n, other_nm=str(other), opening_nm=str(opening), **pair
        )
    return gates
