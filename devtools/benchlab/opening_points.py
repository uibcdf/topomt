"""Bound clearance across complete DFN opening supports and verify point ownership."""

from fractions import Fraction as F

from devtools.benchlab.corridor_path import _opening, _pair
from devtools.benchlab.junction_reference import _clip
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.shape_study import locate
from devtools.benchlab.wall_rays import _compare_entry
from devtools.reference_validator.model import Atom, Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from devtools.reference_validator.verify.polytope import _canonical, _dot, _evaluate
from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData


def _bound(radius, d2):
    return dict(
        radius_nm=str(radius),
        d2_nm2=str(d2),
        limit_nm=_pair(_sqrt(d2, 192) - _exact(radius)),
    )


def _key(bound):
    return F(bound['radius_nm']), F(bound['d2_nm2'])


def _partition_maxima(triangle, sites):
    # On a nearest-site polygon the squared distance to its owner is
    # convex. A maximum occurs at a vertex, even for a clipped edge.
    scores = {}
    for owner in sorted(sites):
        polygon = triangle
        for other in sorted(sites - {owner}):
            normal = [2 * (b - a) for a, b in zip(owner, other, strict=True)]
            rhs = _dot(other, other) - _dot(owner, owner)
            polygon = _clip(polygon, _canonical(tuple([*normal, rhs])))
            if not polygon:
                break
        for p in polygon:
            scores[p] = _squared(p, owner)
    maximum = max(scores.values())
    return maximum, sorted(p for p, value in scores.items() if value == maximum)


def _all_atoms(p, atoms, bound):
    best = None
    ties: list[int] = []
    for a in atoms:
        key = (a.radius, _squared(p, a.center))
        order = 1 if best is None else _compare_entry(key, best)
        if order > 0:
            best = key
            ties.clear()
        if order >= 0:
            ties.append(a.source_id)
    if best is None or _compare_entry(best, bound) < 0:
        raise ArithmeticError('Invalid upper bound for this triangle')
    return dict(
        xyz_nm=list(map(str, p)),
        ties=sorted(ties),
        attains=_compare_entry(best, bound) == 0,
        limit_nm=_bound(*best)['limit_nm'],
    )


@attributed('geometry', route='benchlab', retain=False)
def triangle_maxima(face: list[Atom], atoms: list[Atom]) -> dict:
    """Find all maxima of the equal-radius relaxation on a hull triangle.

    Add omitted equal-radius competitors until every relaxed maximum
    survives that radius class. Check the complete physical model at
    each surviving position. Other radii can make the bound loose.
    """
    triangle = sorted(a.center for a in face)
    if (
        len(face) != 3
        or len(set(triangle)) != 3
        or len({a.radius for a in face}) != 1
        or not all(a in atoms for a in face)
    ):
        raise ValueError('Expected three source sites of a common radius')
    radius = face[0].radius
    sites = set(triangle)
    remaining = {a.center for a in atoms if a.radius == radius} - sites
    while True:
        d2, points = _partition_maxima(triangle, sites)
        extra = {q for q in remaining if any(_squared(p, q) < d2 for p in points)}
        if not extra:
            break
        sites.update(extra)
        remaining.difference_update(extra)
    return dict(
        upper=_bound(radius, d2),
        active_sites=sorted(
            a.source_id for a in atoms if a.radius == radius and a.center in sites
        ),
        points=[_all_atoms(p, atoms, (radius, d2)) for p in points],
    )


def position(record: dict) -> tuple:
    """Read an exact point from a stored candidate in nm."""
    return point(list(map(F, record['xyz_nm'])))


def _mouth(model, data, graph, mouth):
    atoms = {a.source_id: a for a in model.atoms}
    planes = domain_planes(model)
    faces = []
    candidates = {}
    upper = None
    for pid in mouth['patch_ids']:
        patch = graph['patches'][pid]
        face = [atoms[i] for i in patch['atom_indices']]
        if not patch['on_hull'] or not any(
            all(_evaluate(plane, a.center) == 0 for a in face) for plane in planes
        ):
            raise ValueError('Expected a supported hull patch')
        entry = triangle_maxima(face, list(model.atoms))
        entry.update(patch_id=pid, atom_ids=patch['atom_indices'])
        faces.append(entry)
        if upper is None or _compare_entry(_key(entry['upper']), _key(upper)) < 0:
            upper = entry['upper']
        for row in entry['points']:
            p = position(row)
            if not point_is_free(model, p):
                row['status'] = 'obstructed'
                continue
            loc = locate(data, p)
            if pid not in loc['patch_ids']:
                row['status'] = 'other_patch'
                continue
            if (
                _opening(graph, loc) != mouth['id']
                or loc['component_id'] != mouth['component_id']
            ):
                raise ArithmeticError('Inconsistent endpoint ownership')
            row['status'] = 'eligible'
            candidates[p] = dict(
                row, patch_ids=sorted(set(loc['patch_ids']) & set(mouth['patch_ids']))
            )
    if upper is None:
        raise ValueError('Empty opening')
    records = [candidates[p] for p in sorted(candidates)]
    # A shared edge contributes one physical point, with every incident patch.
    for row in records:
        row['attains'] = _all_atoms(position(row), model.atoms, _key(upper))['attains']
    return dict(
        opening=mouth['id'],
        component=mouth['component_id'],
        faces=faces,
        upper=upper,
        attained=any(p['attains'] for p in records),
        candidates=records,
    )


@attributed('dfnd', route='benchlab', retain=False)
def openings(model: Model, data: DFNDData) -> list[dict]:
    """Check both openings of the unique two-mouth component, if present."""
    _check_model(data, model)
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError('Expected a strict DFN')
    eligible = [c for c in graph['components'] if len(c['opening_ids']) == 2]
    if not eligible:
        return []
    (component,) = eligible
    mouths = {m['id']: m for m in graph['openings']}
    return [_mouth(model, data, graph, mouths[i]) for i in component['opening_ids']]
