"""Compare first-exit directions with the actual faces of each dry bank."""

from fractions import Fraction as F
from math import sqrt

from devtools.benchlab.boundary_projection import _directions, angular_pattern
from devtools.benchlab.route_escape import Station, _dot
from devtools.reference_validator.model import Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import volume
from devtools.reference_validator.verify.polytope import _cross
from topomt.dfnd.data import DFNDData


def minimum_squared(offsets: list, d: tuple, a: int, b: int) -> F:
    """Minimize squared distance to the segment [0, (a/b)d] in lattice units."""
    norm = _dot(d, d)
    if not offsets or not norm or b <= 0 or a <= 0:
        raise ValueError('Expected sites, nonzero direction and positive length')
    # Compare integer numerators over a common denominator, including both ends.
    denom = norm * b**2
    best = _dot(offsets[0], offsets[0]) * denom
    for q in offsets:
        s = _dot(q, d)
        value = _dot(q, q) * denom
        if s * b > norm * a:
            value += norm * a * (a * norm - 2 * b * s)
        elif s > 0:
            value -= b**2 * s**2
        if value < best:
            best = value
    return F(best, denom)


def sky(models: list[Model], p: tuple, height: int, half_width_nm: F) -> list[dict]:
    """Reuse finite-segment minima across equal-atom-radius queries at one point."""
    if not models or height <= 0 or half_width_nm < 0:
        raise ValueError('Expected models, a grid and a nonnegative slab width')
    first = models[0]
    if any(m.atoms != first.atoms or m.domain != first.domain for m in models):
        raise ValueError('Different frames or hulls')
    if len({a.radius for a in first.atoms}) != 1:
        raise ValueError('This comparison requires equal atomic radii')
    stations = [Station(m, p) for m in models]
    base = stations[0]
    offsets = [v for v, _ in base.balls]
    thresholds = [((first.atoms[0].radius + m.probe) * base.scale) ** 2 for m in models]
    clear: list[list] = [[] for _ in models]
    blocked: list[list] = [[] for _ in models]
    in_slab = [0] * len(models)
    # The (4,3,0) normal has length five. Both endpoints suffice by convexity.
    half = 5 * half_width_nm * base.scale
    for row in _directions(height):
        for d in row:
            a, b = 1, 0
            for normal, slack in base.planes:
                den = _dot(normal, d)
                if den > 0 and slack * b < a * den:
                    a, b = slack, den
            limit = minimum_squared(offsets, d, a, b)
            inside = a * abs(4 * d[0] + 3 * d[1]) <= half * b
            for i, at in enumerate(stations):
                free = limit > thresholds[i]
                if free != (at.shoot(d) is not None):
                    raise ValueError('Ray clearance disagrees with first crossing')
                if free and inside:
                    in_slab[i] += 1
                (clear[i] if free else blocked[i]).append(d)
    return [
        dict(
            exits=len(opened),
            in_slab=count,
            total=2 * height**2,
            visible=angular_pattern(opened),
            blocked=angular_pattern(closed),
        )
        for opened, closed, count in zip(clear, blocked, in_slab, strict=True)
    ]


def outward(vertices: list[tuple], interior: tuple) -> tuple:
    """Orient a planar polygon's area vector away from an interior dry point."""
    vectors = [
        _cross(a, b) for a, b in zip(vertices, vertices[1:] + vertices[:1], strict=True)
    ]
    normal = tuple(sum(x) / F(2) for x in zip(*vectors, strict=True))
    sign = _dot(normal, interior) - _dot(normal, vertices[0])
    if not sign:
        raise ValueError('Degenerate polygon or coplanar interior')
    return normal if sign < 0 else tuple(-v for v in normal)


def surface(vectors: list[tuple]) -> dict:
    """Keep the signed area vector alongside area-weighted angular moments."""
    areas = [sqrt(_dot(v, v)) for v in vectors]
    return dict(
        pieces=len(areas),
        area_nm2=sum(areas),
        moments=angular_pattern(vectors, areas),
        area_vector_nm2=[str(sum(v[i] for v in vectors)) for i in range(3)],
    )


def banks(model: Model, original: DFNDData) -> dict:
    """Check positive-area dry components by exact area vector and volume closure."""
    query = original.dfn.query.replace(dry_adjacency='positive_area')
    result = original.network.get_topography(
        query=query, backend='python', workers=1, min_size=0
    )
    data = DFNDData(original.network, result)
    raw = data.raw
    graph = raw['region_graph']
    xyz = {a.source_id: a.center for a in model.atoms}
    dry = {
        c['tetrahedron_id']: [xyz[i] for i in c['atom_indices']]
        for c in graph['cells']
        if c['rule'] != 'flat' and not c['region_ids']
    }
    groups = [sorted(map(int, bank.node_indices)) for bank in data.dfn.components.dry]
    if sorted(i for ids in groups for i in ids) != sorted(dry):
        raise ValueError('Missing or repeated dry cells')
    faces: dict[int, list] = {i: [] for i in dry}
    for row in raw['dry_interfaces']:
        i = row['tetrahedron_id']
        polygon = (
            [point(list(map(F, v))) for v in row['polygon_nm']]
            if 'polygon_nm' in row
            else [xyz[k] for k in row['atom_indices']]
        )
        center = tuple(sum(axis) / 4 for axis in zip(*dry[i], strict=True))
        vector = outward(polygon, center)
        if _dot(vector, vector) != F(row['area_squared_nm4']):
            raise ValueError('Inconsistent contact area')
        faces[i].append((row['interface_kind'], vector, _dot(vector, polygon[0])))
    results = []
    for ids in groups:
        pieces = [r for i in ids for r in faces[i]]
        vectors = [v for _, v, _ in pieces]
        expected = sum(volume(Tetrahedron(tuple(dry[i]))) for i in ids)
        if (
            any(map(sum, zip(*vectors, strict=True)))
            or sum(r[2] for r in pieces) != 3 * expected
        ):
            raise ValueError('Unbalanced area vectors or volume of a dry bank')
        results.append(
            dict(
                ids=ids,
                volume_nm3=str(expected),
                support=sorted(sorted(graph['cells'][i]['atom_indices']) for i in ids),
                shore=surface([v for k, v, _ in pieces if k == 'shore']),
                hull=surface([v for k, v, _ in pieces if k == 'hull_blocked']),
            )
        )
    return dict(cells=len(dry), banks=results)
