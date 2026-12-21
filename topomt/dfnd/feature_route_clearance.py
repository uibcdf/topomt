"""Measure clearance of a supplied polyline on its captured strict parent."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise
from numbers import Real

import numpy as np

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import locate_anchor
from .core.probe_regions import along
from .face_contacts import _checked_graph
from .feature_axial_throat import _interval_nm, _nm, _segment_sites, _steric_atoms
from .feature_depth import _parent
from .identity import _digest


def _positions(route):
    if not puw.is_quantity(route) or not puw.check(route, dimensionality={'[L]': 1}):
        raise ValueError('Route positions require explicit length units')
    values = np.asarray(puw.get_value(route, to_unit='nm'))
    if values.ndim != 2 or values.shape[1] != 3 or len(values) < 2:
        raise ValueError('A route requires at least two Cartesian positions')
    try:
        raw = values.tolist()
        if any(
            isinstance(v, bool) or not isinstance(v, Real) for row in raw for v in row
        ):
            raise ValueError('Expected real coordinates')
        positions = [tuple(map(F, row)) for row in raw]
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError('Route positions must be finite real numbers') from exc
    if any(a == b for a, b in pairwise(positions)):
        raise ValueError('Consecutive route positions must be distinct')
    return positions


@attributed('component_analysis')
def _feature_route_clearance(data, feature, route):
    graph, key = _checked_graph(data)
    _, parent = _parent(data, feature)
    positions = _positions(route)
    probe, network = F(data.dfn.query.probe_radius), data.network
    result = dict(
        feature_id=feature.feature_id,
        component_id=parent['id'],
        component_key=parent['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        method='polyline_clearance',
        probe_radius_nm=float(probe),
        route_nm=[_nm(p) for p in positions],
        endpoint_opening_ids=[],
        limiting_positions=[],
        capacity_interval=None,
        source_attribution=data.attribution,
    )
    for index, p in enumerate(positions):
        hit = locate_anchor(data, puw.quantity(list(p), 'nm'))
        if hit['fit'] in ('overlap', 'contact'):
            return dict(result, status='unavailable', reason='blocked_route')
        if hit['component_id'] != parent['id']:
            return dict(result, status='unavailable', reason='unassigned_route_vertex')
        if index in (0, len(positions) - 1):
            result['endpoint_opening_ids'].append(
                [
                    oid
                    for oid in parent['opening_ids']
                    if not set(hit['patch_ids']).isdisjoint(
                        graph['openings'][oid - 1]['patch_ids']
                    )
                ]
            )

    # The hull is convex and every segment has both endpoints on the parent.
    # All-atom clearance therefore checks the full route between those endpoints.
    atoms = _steric_atoms(network)
    capacity_lo = capacity_hi = None
    minima = []
    for index, (start, end) in enumerate(pairwise(positions)):
        length2, sites = _segment_sites(start, end, atoms)
        for site in sites:
            t = max(F(0), min(F(1), site.parameter))
            lo, hi = site.clearance(t, length2)
            capacity_lo = lo if capacity_lo is None else min(capacity_lo, lo)
            capacity_hi = hi if capacity_hi is None else min(capacity_hi, hi)
            if lo <= capacity_hi:
                minima.append((lo, index, t, site.source_id))
    if capacity_lo is None or capacity_hi is None:
        raise ValueError('The parent has no atom spheres')
    result['capacity_interval'] = _interval_nm(capacity_lo, capacity_hi)
    if capacity_hi <= probe:
        return dict(result, status='unavailable', reason='blocked_route')
    if capacity_lo <= probe:
        return dict(result, status='unresolved', reason='uncertain_route_clearance')
    candidates = defaultdict(set)
    for lower, segment, t, atom in minima:
        if lower <= capacity_hi:
            candidates[segment + t].add(atom)
    for parameter, sources in sorted(candidates.items()):
        segment = min(int(parameter), len(positions) - 2)
        p = along(positions[segment], positions[segment + 1], parameter - segment)
        result['limiting_positions'].append(
            dict(
                route_parameter=str(parameter),
                position_nm=_nm(p),
                atom_indices=sorted(sources),
                terminal=parameter in (0, len(positions) - 1),
            )
        )
    return dict(result, status='measured', reason=None)
