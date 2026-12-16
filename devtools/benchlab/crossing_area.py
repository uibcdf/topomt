"""Bound the free area of each connected planar crossing of a strict DFN."""

from collections import defaultdict
from fractions import Fraction

from devtools.benchlab.probe_access_volumes import _assigned_triangles, _sum
from devtools.benchlab.regional_volumes import agree
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import (
    _exact,
    _Interval,
    _outward,
    _sqrt,
)
from devtools.reference_validator.verify.edge_volume import _angle, _face_minimum
from devtools.reference_validator.verify.geometry import _squared
from topomt._ackredit import attributed
from topomt.dfnd.core.mesh_seams import _area, _intersection
from topomt.dfnd.core.probe_regions import ProbeAtlas, _cap, cross, dot, sub

BITS = 128


def _outside(v0, v1, cut2):
    """Select exact exterior intervals along an edge before bounding endpoints."""
    if cut2 <= 0:
        yield _exact(v0), _exact(v1)
        return
    cut = _sqrt(cut2, BITS)
    if v0 < 0 and v0**2 > cut2:
        yield _exact(v0), _exact(v1) if v1 < 0 and v1**2 >= cut2 else _exact(0) - cut
    if v1 > 0 and v1**2 > cut2:
        yield _exact(v0) if v0 > 0 and v0**2 >= cut2 else cut, _exact(v1)


def _triangle(triangle, center, weight):
    """Integrate the exterior of one disk by a planar divergence theorem."""
    a, b, c = (sub(p, center) for p in triangle)
    normal = cross(sub(b, a), sub(c, a))
    n2 = dot(normal, normal)
    distances = tuple(dot(v, v) for v in (a, b, c))
    if not n2 or max(distances) <= weight:
        return _exact(0)
    radius2 = weight - Fraction(dot(a, normal) ** 2, n2)
    if radius2 <= 0 or (
        min(distances) >= weight
        and _squared(_face_minimum(center, triangle), center) >= weight
    ):
        # No positive disk overlap. Avoid cancellation on short cut edges.
        # Scale the dyadic resolution with the norm for very small triangles
        # while keeping the denominators of long area sums powers of two.
        deficit = max(0, n2.denominator.bit_length() - n2.numerator.bit_length())
        return _sqrt(n2, BITS + (deficit + 1) // 2) / _exact(2)
    # In plane coordinates x relative to the projected disk center, use
    # x (1 - R²/|x|²)/2 outside and zero inside. The field vanishes on the
    # circle and has unit exterior divergence, so only straight edges remain.
    result = _exact(0)
    for y, z in ((a, b), (b, c), (c, a)):
        e = sub(z, y)
        det = dot(cross(y, e), normal)
        if not det:
            continue
        length2 = dot(e, e)
        v = dot(y, e)
        s2 = Fraction(det**2, n2)
        s = _sqrt(s2, BITS)
        for lo, hi in _outside(v, v + length2, length2 * radius2 - s2):
            angle = _angle(hi / s, BITS) - _angle(lo / s, BITS)
            term = s * (hi - lo) / _exact(length2) - _exact(radius2) * angle
            result = result + term if det > 0 else result - term
    return _outward(result / _exact(2), BITS)


def _partition(atlas: ProbeAtlas, corners: tuple) -> tuple:
    """Keep the planar locator and its disjoint integration triangles together."""
    polygon = tuple(point(list(map(Fraction, p))) for p in corners)
    a, b, c = polygon[:3]
    normal = cross(sub(b, a), sub(c, a))
    if not any(normal) or any(dot(normal, sub(p, a)) for p in polygon):
        raise ValueError(
            'Expected a planar polygon with a nondegenerate first triangle'
        )
    omit = max(range(3), key=lambda k: abs(normal[k]))
    axes = tuple(k for k in range(3) if k != omit)
    support = atlas.polygon(polygon)
    triangles: list[tuple] = []
    if not support.pieces:
        return support, triangles
    seen = set()
    for i, raw in support.cells.items():
        face = _cap(raw, normal)
        # A bisector can coincide with the plane. Both sites then induce
        # the same disk and identical full-dimensional cells.
        if len(face) < 3 or face in seen:
            continue
        seen.add(face)
        labels = {p: support.labels[p] for p in face if p in support.labels}
        center = atlas.xyz[i]
        for tri, key in _assigned_triangles(face, center, labels):
            triangles.append((key, tri, i))
    if sum(_area(face, axes) for face in seen) != _area(polygon, axes):
        raise ArithmeticError('Power cells do not cover the polygon')
    return support, triangles


def areas(atlas: ProbeAtlas, corners: tuple) -> dict[tuple, _Interval]:
    """Measure a convex planar polygon in atlas units, returning nm² per witness."""
    support, triangles = _partition(atlas, corners)
    totals = {key: _exact(0) for key in support.pieces}
    for key, tri, i in triangles:
        totals[key] += _triangle(tri, atlas.xyz[i], atlas.weights[i])
    result = {k: v / _exact(atlas.scale**2) for k, v in totals.items()}
    if any(
        v.lower <= 0 or v.upper - v.lower > Fraction(1, 10**12) for v in result.values()
    ):
        raise ArithmeticError('Unresolved free crossing area')
    return result


def _match(atlas, polygon, records):
    parts = areas(atlas, polygon)
    ids = {
        tuple(Fraction(x) * atlas.scale for x in p['witness_nm']): p['id']
        for p in records
    }
    if len(ids) != len(records) or ids.keys() != parts.keys():
        raise ValueError('Incomplete or repeated crossing witnesses')
    return {ids[k]: v for k, v in parts.items()}


@attributed('geometry', route='benchlab', retain=False)
def inventory(model: Model, graph: dict) -> tuple[dict, dict]:
    """Return patch and seam areas, requiring coverage of both sides of every seam."""
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    sites = {a.source_id: atlas.xyz[i] for i, a in enumerate(model.atoms)}
    triangles = {
        p['id']: tuple(sites[i] for i in p['atom_indices']) for p in graph['patches']
    }
    groups = defaultdict(list)
    for p in graph['patches']:
        groups[triangles[p['id']]].append(p)
    patches = {}
    for tri, records in groups.items():
        patches.update(_match(atlas, tri, records))
    overlaps = defaultdict(list)
    links = defaultdict(set)
    for s in graph['seams']:
        left, right = s['patch_ids']
        overlaps[tuple(sorted((triangles[left], triangles[right])))].append(s)
        for i in (left, right):
            links[i].add(s['id'])
    seams = {}
    for (first, second), records in overlaps.items():
        a, b, c = first
        polygon = _intersection(first, second, cross(sub(b, a), sub(c, a)))
        seams.update(_match(atlas, polygon, records))
    if len(patches) != len(graph['patches']) or len(seams) != len(graph['seams']):
        raise ValueError('Duplicate patch or seam identifiers')
    for p in graph['patches']:
        i = p['id']
        side = not p['on_hull'] and len(p['region_ids']) == 1
        if side != bool(links[i]) or links[i] != set(p.get('seam_ids', ())):
            raise ValueError('Missing or misplaced seam')
        if side and not agree(_sum(seams[s] for s in links[i]), patches[i]):
            raise ArithmeticError('Seams do not cover the free patch')
    return patches, seams
