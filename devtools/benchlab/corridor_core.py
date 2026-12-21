"""Estimate a three-arm junction from wall-centered terminal corridors."""

from fractions import Fraction as F

from devtools.benchlab import corridor_path as route
from devtools.benchlab.aperture import Sections
from devtools.benchlab.shape_study import locate
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import (
    contains,
    point_is_free,
    segment_is_free,
)
from devtools.reference_validator.verify.polytope import _cross, _dot, _evaluate
from topomt.dfnd.feature_depth import _parent

DEPTHS = (F(1, 2), F(1), F(2))
SCALES = ('shallow', 'deep')


def _minus(a, b):
    return point([x - y for x, y in zip(a, b, strict=True)])


def _record(p):
    return list(map(str, p))


def _rounded(p):
    grid = 1 << 40
    return point([F(round(v * grid), grid) for v in p])


def _unit(v):
    length = _sqrt(_dot(v, v), 64).upper
    return point([x / length for x in v])


def _distance_squared(p, anchor, direction):
    residual = _minus(p, anchor)
    return _dot(residual, residual) - _dot(residual, direction) ** 2 / _dot(
        direction, direction
    )


def fit_approaches(lines: list[tuple]) -> tuple | None:
    """Return the least-squares point and squared offsets in input length units.

    Each anchored line supplies the perpendicular projector
    I - vv^T/(v^Tv). Directions need not be unit vectors. Parallel
    lines leave an unresolved axial degree of freedom.
    """
    matrix = [[F(0)] * 3 for _ in range(3)]
    rhs = [F(0)] * 3
    for anchor, original in lines:
        vector = point(original)
        length_squared = _dot(vector, vector)
        if not length_squared:
            raise ValueError('An approach line requires a direction')
        for i, vi in enumerate(vector):
            row = point(
                [int(i == j) - vi * vj / length_squared for j, vj in enumerate(vector)]
            )
            matrix[i] = [a + b for a, b in zip(matrix[i], row, strict=True)]
            rhs[i] += _dot(row, anchor)
    a, b, c = map(point, matrix)
    cofactors = (_cross(b, c), _cross(c, a), _cross(a, b))
    determinant = _dot(a, cofactors[0])
    if not determinant:
        return None
    center = point(
        [
            sum(v[j] * s for v, s in zip(cofactors, rhs, strict=True)) / determinant
            for j in range(3)
        ]
    )
    return center, tuple(_distance_squared(center, p, v) for p, v in lines)


def _mouth_frame(model, graph, oid):
    patches = graph['openings'][oid - 1]['patch_ids']
    centers = {a.source_id: a.center for a in model.atoms}
    planes = domain_planes(model)
    normals = []
    faces = {tuple(sorted(graph['patches'][i]['atom_indices'])) for i in patches}
    for face in sorted(faces):
        a, b, c = [centers[i] for i in face]
        (support,) = [h for h in planes if not any(_evaluate(h, p) for p in (a, b, c))]
        vector = _cross(_minus(b, a), _minus(c, a))
        contrary = _dot(vector, support) > 0
        normals.append(point([-v if contrary else v for v in vector]))
    inward = point(list(map(sum, zip(*normals, strict=True))))
    if not any(inward):
        return None
    length = max(map(abs, inward))
    # Quantize only the proposed normal. All tests of the resulting plane
    # and its paths use received rational coordinates.
    normal = point([round((v / length) * (1 << 24)) for v in inward])
    if any(_dot(normal, n) <= 0 for n in normals):
        return None
    selected = route._terminal(model, graph, oid)
    seed = route._witness(graph['patches'][selected])
    if any(_evaluate(h, seed) == 0 and _dot(h, normal) >= 0 for h in planes):
        return None
    return seed, normal, selected


def _centroid(cut, patch):
    row = cut.parts[patch]
    if row.centroid_state != 'inside':
        return None
    candidate = _rounded([(v.lower + v.upper) / 2 for v in row.centroid])
    offset = _dot(cut.n, _minus(cut.p, candidate)) / _dot(cut.n, cut.n)
    p = along(candidate, cut.n, offset)
    return p if contains(cut.model.domain, p) and cut.locate(p) == patch else None


def _choose_station(model, cut, projected, previous):
    straight = cut.locate(projected)
    if straight is not None and segment_is_free(model, previous, projected):
        center = _centroid(cut, straight)
        if center is not None and segment_is_free(model, previous, center):
            return straight, center, 'projected_seed'
        return None
    visible = []
    for patch in range(len(cut.parts)):
        center = _centroid(cut, patch)
        if center is not None and segment_is_free(model, previous, center):
            visible.append((patch, center, 'visible_centroid'))
    return visible[0] if len(visible) == 1 else None


def _approach(model, sections, checker, graph, oid):
    frame = _mouth_frame(model, graph, oid)
    if frame is None:
        return dict(status='unresolved_mouth_frame')
    seed, normal, patch_id = frame
    direction = _unit(normal)
    previous = seed
    info = dict(
        mouth_patch_id=patch_id,
        seed_nm=_record(seed),
        inward_normal=_record(normal),
        stations=[],
    )
    for multiple in DEPTHS:
        projected = along(seed, direction, model.probe * multiple)
        if not contains(model.domain, projected):
            return dict(info, status='section_outside_hull', depth_r=str(multiple))
        cut = sections.cut(projected, normal)
        found = _choose_station(model, cut, projected, previous)
        if found is None:
            return dict(info, status='unresolved_station', depth_r=str(multiple))
        patch, p, method = found
        proof = checker.cut(projected, normal)
        independent_id = proof.locate(p)
        record = proof.parts[independent_id]
        if len(cut.parts) != len(proof.parts):
            raise ArithmeticError(
                'Transverse section pieces disagree with the independent reference'
            )
        row = cut.parts[patch]
        info['stations'].append(
            dict(
                depth_r=str(multiple),
                center_nm=_record(p),
                section_origin_nm=_record(projected),
                native_piece=patch,
                checked_piece=independent_id,
                method=method,
                section_pieces=len(proof.parts),
                hull_openings=record['openings'],
                area_nm2=route._pair(row.area),
            )
        )
        if record['openings']:
            return dict(info, status='section_reaches_hull', depth_r=str(multiple))
        previous = p
    return dict(info, status='checked')


def _fit_center(model, data, component, paths, index):
    lines = [
        (path[index], _minus(path[index + 1], path[index])) for path in paths.values()
    ]
    if any(not any(vector) for _, vector in lines):
        return dict(status='coincident_stations')
    fitted = fit_approaches(lines)
    if fitted is None:
        return dict(status='unresolved_fit')
    exact, residuals = fitted
    center = _rounded(exact)
    results = dict(center_nm=_record(center), fitted_residual_nm2=_record(residuals))
    if max(residuals) > (model.probe / 2) ** 2:
        return dict(results, status='approaches_do_not_converge')
    if not contains(model.domain, center) or not point_is_free(model, center):
        return dict(results, status='blocked_center')
    graph = data.dfn.region_graph
    center_owner = locate(data, center)
    if (
        center_owner['component_id'] != component['id']
        or center_owner['hull'] != 'interior'
    ):
        return dict(results, status='wrong_center_owner')
    checked = {}
    for (oid, path), (_, v) in zip(paths.items(), lines, strict=True):
        if _dot(_minus(center, path[-1]), v) <= 0:
            return dict(results, status='backward_extrapolation', opening_id=oid)
        complete = [*path, center]
        metrics = route.measure(model, complete)
        if not metrics['clear']:
            return dict(
                results, status='obstructed_approach', opening_id=oid, route=metrics
            )
        loc = locate(data, path[0])
        if loc['component_id'] != component['id'] or route._opening(graph, loc) != oid:
            raise ArithmeticError('An approaching route has lost its original mouth')
        checked[oid] = metrics
    return dict(results, status='localized', routes=checked)


def localize(model, data, feature, checker):
    """Build an optional, verified straight-approach proposal on a strict parent."""
    graph, component = _parent(data, feature)
    mouths = component['opening_ids']
    out = dict(
        opening_ids=mouths,
        model_sha256=model.digest,
        result_key=data.dfn.parameters['result_key'],
    )
    if len(mouths) != 3:
        return dict(out, status='requires_three_openings')
    sections = Sections(model)
    approaches = {i: _approach(model, sections, checker, graph, i) for i in mouths}
    out['approaches'] = approaches
    if any(row['status'] != 'checked' for row in approaches.values()):
        return dict(out, status='unresolved_approach', fits={})
    paths = {
        i: [
            point(list(map(F, p)))
            for p in [row['seed_nm'], *(s['center_nm'] for s in row['stations'])]
        ]
        for i, row in approaches.items()
    }
    fits = {
        name: _fit_center(model, data, component, paths, depth)
        for depth, name in enumerate(SCALES, 1)
    }
    status = (
        'localized'
        if any(f['status'] == 'localized' for f in fits.values())
        else 'unresolved_fit'
    )
    return dict(out, status=status, fits=fits)


def proposed_boundaries(probe, fit, multiple):
    """Construct transverse cuts along the checked final segments of a fit."""
    center = point(list(map(F, fit['center_nm'])))
    offset = probe * multiple
    stations = []
    for path in fit['routes'].values():
        penultimate = point(list(map(F, path['points_nm'][-2])))
        v = _minus(penultimate, center)
        if _dot(v, v) <= offset**2:
            return None
        stations.append((along(center, _unit(v), offset), v))
    return stations
