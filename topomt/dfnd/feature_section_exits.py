"""Check exact finite straight exit witnesses in supplied transverse sections."""

from fractions import Fraction as F
from functools import cache

from topomt._ackredit import attributed

from ._anchor import _AnchorLookup, _coordinates_nm
from ._channel_geometry import _clear_segment, ray
from ._component_graph import _incidence
from .boundary_passage import _patch_passage
from .core._homogeneous import homogeneous
from .core.probe_regions import cross, dot
from .core.section_partition import _hull, integer_plane
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .identity import _digest
from .region_graph import _probe_atlas


def _frame(normal):
    """Choose a fixed roll in Cartesian coordinates, without rounding."""
    n, _ = integer_plane(normal, F(0))
    axis = min(range(3), key=lambda j: abs(n[j]))
    first = cross(n, tuple(int(i == axis) for i in range(3)))
    directions = [
        integer_plane(tuple(sign * v for v in u), F(0))[0]
        for u in (first, cross(n, first))
        for sign in (1, -1)
    ]
    return n, sorted(directions)


def _terminal_roles(patch_ids, terminals):
    if terminals is None:
        return None
    left, right = terminals
    roles = {
        'terminal_a' if p in left else 'terminal_b' if p in right else 'other'
        for p in patch_ids
    }
    return next(iter(roles)) if len(roles) == 1 else 'ambiguous'


def _station(atlas, planes, locate, parent, patch_opening, terminals, position, normal):
    n, directions = _frame(normal)
    hit = locate(position)
    row = dict(
        position_nm=list(map(str, position)),
        normal=list(n),
        region_ids=hit['region_ids'],
        status='unavailable',
        reason=None,
        rays=[],
    )
    if hit['hull'] != 'interior' or hit['fit'] != 'free':
        return dict(row, reason='requires_free_interior_station')
    if hit['component_id'] != parent:
        return dict(row, reason='station_has_no_matching_parent')

    scaled = tuple(p * atlas.scale for p in position)
    start = homogeneous(scaled)
    max_radius = max(atlas.radii)
    slacks = [(plane, bound - dot(plane, scaled)) for plane, bound in planes]
    if any(slack <= 0 for _, slack in slacks):
        raise ArithmeticError('A located interior station is outside the exact hull')
    for direction in directions:
        distance = min(
            slack / speed
            for plane, slack in slacks
            if (speed := dot(plane, direction)) > 0
        )
        end = ray(scaled, direction, distance)
        hull_point = tuple(p / atlas.scale for p in end)
        result = dict(
            direction=list(direction),
            hull_point_nm=list(map(str, hull_point)),
            status='blocked',
            patch_ids=[],
            opening_ids=[],
            terminal_role=None,
        )
        if _clear_segment(atlas, start, homogeneous(end), max_radius):
            tip = locate(hull_point)
            ids = sorted(patch_opening.keys() & set(tip['patch_ids']))
            if (
                ids
                and tip['hull'] == 'boundary'
                and tip['fit'] == 'free'
                and tip['component_id'] == parent
            ):
                result.update(
                    status='clear',
                    patch_ids=ids,
                    opening_ids=sorted({patch_opening[i] for i in ids}),
                    terminal_role=_terminal_roles(ids, terminals),
                )
            else:
                result['status'] = 'unresolved'
        row['rays'].append(result)
    status = (
        'exit_witnessed'
        if any(r['status'] == 'clear' for r in row['rays'])
        else 'unresolved'
    )
    return dict(
        row,
        status=status,
        reason=None if status == 'exit_witnessed' else 'no_owned_exit_witness',
    )


@attributed('component_analysis')
def _feature_section_exits(topo, feature, sections, terminal_sides, backend):
    data = getattr(topo, 'dfnd', None)
    graph, key = _checked_graph(data)
    _, parent = _parent(data, feature)
    network, probe = data.network, data.dfn.query.probe_radius
    _, _, boundary = _incidence(graph, parent)
    openings = _openings(topo, feature, graph, parent, boundary)
    patch_opening = {pid: oid for oid, o in openings.items() for pid in o['patch_ids']}
    terminals, passage = None, None
    if terminal_sides is not None:
        terminals = tuple(map(set, terminal_sides))
        if any(not side <= patch_opening.keys() for side in terminals):
            raise ValueError(
                'Both terminal sides must belong to the selected wet parent'
            )
        passage = _patch_passage(data, *terminals)['status']

    atlas = _probe_atlas(network, probe, backend)
    planes, _ = _hull(network, atlas)
    lookup = _AnchorLookup(data, graph, atlas)

    @cache
    def locate(position):
        return lookup.locate(position)

    return dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=parent['id'],
        component_key=parent['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        method='transverse_hull_rays',
        probe_radius_nm=probe,
        openings=openings,
        terminal_sides=terminal_sides,
        terminal_passage=passage,
        stations=[
            _station(
                atlas,
                planes,
                locate,
                parent['id'],
                patch_opening,
                terminals,
                _coordinates_nm(position),
                normal,
            )
            for position, normal in sections
        ],
        source_attribution=data.attribution,
    )
