"""Read certified chamber peaks and interior throats from a strict parent."""

from fractions import Fraction as F
from functools import cache
from itertools import pairwise

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import _AnchorLookup
from ._channel_geometry import _clear_segment
from ._component_graph import _distances, _incidence
from .core._homogeneous import homogeneous
from .core.axial_capacity import _axial_events, _probe_limits
from .core.probe_regions import ProbeAtlas, along, height
from .face_contacts import _checked_graph
from .feature_axial_chain import _axial_chain, _empty_chain
from .feature_axial_chambers import _axial_chambers, _unmeasured_axial_chambers
from .feature_axial_throat import _nm, _opening_axis, _steric_atoms
from .feature_section_access import _SectionAccess
from .point_passage import _adjacency, _path
from .region_graph import _probe_atlas


def _read_cut(data, backend):
    graph, key = _checked_graph(data)
    atlas = _probe_atlas(data.network, data.dfn.query.probe_radius, backend)
    return graph, key, _AnchorLookup(data, graph, atlas).locate


def _reprobe_evidence(cut, left, right):
    graph, key, locate = cut
    a, b = locate(left), locate(right)
    owners = [a['component_id'], b['component_id']]
    route = None
    if owners[0] is not None and owners[0] == owners[1]:
        comp = graph['components'][owners[0] - 1]
        adjacency, edges, _ = _incidence(graph, comp)
        neighbors = _adjacency(adjacency, edges.values())
        route = _path(
            neighbors, _distances(neighbors, set(a['region_ids'])), set(b['region_ids'])
        )
    return dict(
        result_key=key,
        component_ids=owners,
        anchor_region_ids=[a['region_ids'], b['region_ids']],
        route=route,
    )


def _core_support(reprobe, radius, witness):
    graph, key, locate = reprobe(radius)
    hit = locate(witness)
    cid = hit['component_id']
    if cid is None:
        return None
    component = graph['components'][cid - 1]
    return dict(
        probe_radius_nm=radius,
        result_key=key,
        component_id=cid,
        region_ids=list(component['region_ids']),
        opening_ids=list(component['opening_ids']),
    )


def _first_join(index, minima):
    adjacent = [
        (i, minima[i + 1]['capacity'])
        for i in (index - 1, index)
        if 0 <= i < len(minima) - 2
    ]
    low = max(bounds[0] for _, bounds in adjacent)
    high = max(bounds[1] for _, bounds in adjacent)
    return (low, high), [i for i, bounds in adjacent if bounds[1] >= low]


def _routes(left, throat, right, transverse, atoms, hull, high):
    routes = [[left, throat, right]]
    xyz, radii = zip(*atoms.values(), strict=True)
    atlas = ProbeAtlas(xyz, radii, high)
    bound = max(atlas.radii)

    def point_atlas(p):
        return homogeneous(tuple(x * atlas.scale for x in p))

    prefix = along(left, throat, F(1, 2))
    middle = along(left, prefix, F(1, 2))
    a, b = point_atlas(left), point_atlas(prefix)
    # The straight route fixes the global limit. A detour lies before that
    # section, where every replacement segment must clear its upper bound.
    for power in range(1, 13):
        for tangent in transverse:
            q = tuple(
                x + t / (1 << power) for x, t in zip(middle, tangent, strict=True)
            )
            if any(height(plane, q) >= 0 for plane in hull):
                continue
            witness = point_atlas(q)
            if _clear_segment(atlas, a, witness, bound) and _clear_segment(
                atlas, witness, b, bound
            ):
                routes.append([left, q, prefix, throat, right])
                return [[_nm(p) for p in line] for line in routes]
    return [[_nm(p) for p in line] for line in routes]


@attributed('component_analysis')
def _feature_axial_capacity(
    topo, feature, backend, *, include_chambers=False, include_chamber_chain=False
):
    access = _SectionAccess(topo, feature, backend)
    data, parent = access.data, access.parent
    assert data is not None  # _SectionAccess verified the captured graph.
    atoms = _steric_atoms(data.network)
    result = dict(
        **access.context,
        method='certified_axial_capacity',
        axis_nm=None,
        opening_ids=list(parent['opening_ids']),
        contained_atom_indices=[],
        cores=[],
        throats=[],
    )
    if include_chambers:
        result['chambers'] = _unmeasured_axial_chambers(
            'requires_resolved_axial_capacity'
        )
    if include_chamber_chain:
        result['chamber_chain'] = _empty_chain('requires_resolved_axial_capacity')
    if len(parent['opening_ids']) != 2:
        return dict(result, status='unavailable', reason='requires_two_openings')
    ends = _opening_axis(
        data, access.graph, parent, {i: a[0] for i, a in atoms.items()}, backend=backend
    )
    if not ends or ends[0][0] == ends[1][0]:
        return dict(result, status='unavailable', reason='opening_centers_unassigned')
    axis = (ends[0][0], ends[1][0])
    result.update(axis_nm=[_nm(p) for p in axis], opening_ids=[row[1] for row in ends])
    geometry, reason = _axial_events(atoms, axis)
    if geometry is None:
        return dict(result, status='unavailable', reason=reason)
    peaks, minima, contained, transverse = geometry
    if any(c['capacity'][0] <= F(data.dfn.query.probe_radius) for c in minima):
        return dict(
            result, status='unavailable', reason='axis_not_strictly_free_at_capture'
        )
    hull = tuple((m, F(d, access.atlas.scale)) for m, d in access.hull[0])
    result['contained_atom_indices'] = contained

    @cache
    def reprobe(radius):
        return _read_cut(
            data.at_probe(puw.quantity(radius, 'nm'), backend=backend, workers=1),
            backend,
        )

    complete = True
    for i, peak in enumerate(peaks):
        hit = access.locate(access.scaled(peak['witness']))
        if hit['component_id'] != parent['id']:
            return dict(
                result, status='unresolved', reason='peak_has_no_matching_parent'
            )
        join, join_ids = _first_join(i, minima)
        peak_low, peak_high = peak['capacity']
        support_radius = float((join[1] + peak_low) / 2)
        support = (
            _core_support(reprobe, support_radius, peak['witness'])
            if join[1] < F(support_radius) < peak_low
            else None
        )
        complete = complete and support is not None
        result['cores'].append(
            dict(
                core_id=i,
                position_interval_nm=[
                    list(map(str, sorted(pair))) for pair in peak['position']
                ],
                witness_nm=_nm(peak['witness']),
                capacity_interval_nm=list(map(str, peak['capacity'])),
                first_join_capacity_interval_nm=list(map(str, join)),
                first_join_throat_indices=join_ids,
                prominence_interval_nm=list(
                    map(str, (peak_low - join[1], peak_high - join[0]))
                ),
                probe_bracket_nm=_probe_limits(peak['capacity']),
                atom_indices=peak['atoms'],
                region_ids=hit['region_ids'],
                support=support,
            )
        )

    for i, ((a, b), throat) in enumerate(
        zip(pairwise(peaks), minima[1:-1], strict=True)
    ):
        left, right = a['witness'], b['witness']
        passing, failing = _probe_limits(throat['capacity'])
        p = _reprobe_evidence(reprobe(passing), left, right)
        f = _reprobe_evidence(reprobe(failing), left, right)
        verified = (
            p['route'] is not None
            and None not in f['component_ids']
            and (f['component_ids'][0] != f['component_ids'][1])
        )
        complete = complete and verified
        result['throats'].append(
            dict(
                core_ids=[i, i + 1],
                position_nm=_nm(throat['position']),
                capacity_interval_nm=list(map(str, throat['capacity'])),
                atom_indices=throat['atoms'],
                passing_probe_nm=passing,
                failing_probe_nm=failing,
                passing=p,
                failing=f,
                status='verified' if verified else 'unresolved',
                routes_nm=_routes(
                    left,
                    throat['position'],
                    right,
                    transverse,
                    atoms,
                    hull,
                    throat['capacity'][1],
                ),
            )
        )
    if include_chambers and complete:
        result['chambers'] = _axial_chambers(access, axis, result, backend)
    if include_chamber_chain and complete:
        result['chamber_chain'] = _axial_chain(access, axis, result, backend)
    return dict(
        result,
        status='resolved' if complete else 'unresolved',
        reason=None if complete else 'incomplete_axial_reprobe_support',
    )
