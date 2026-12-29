"""Replay selective route closures on the sectors returned by a public joint cut."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from typing import Literal
from unittest.mock import patch

from devtools.benchlab import pass_restriction_reference as ref
from devtools.benchlab import surface_pass as base
from devtools.benchlab import surface_wall_sweep as sweep
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.well_collar import _bounds, _overlap, build_network
from devtools.benchlab.wet_feature_baseline import _incidence
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd._component_graph import _partition
from topomt.dfnd.api import _topography_from_dfnd_result

WALLS = '1c8a43134857d8e765f3847caca874b6c95f510434fb6504f42953ca494e3406'
SIDES = ('left', 'right')
DIGESTS = {
    'asymmetric': '298c18a6237f2347204dad0ec801c20d3aaf2e3d3a8799ab7cb831d0c26e8733',
    'symmetric': '01c7e736a544e7d01bba74321997781b1438031727f534a464309b0bb00f4579',
}


def receipt(case: str) -> dict:
    """Read the verified replay bound to the wall study and sector reference."""
    saved = _read(base.CASE / f'{case}_restrictions_v1.json.gz', DIGESTS[case])
    if (
        saved['case'] != case
        or saved['reference_sha256'] != ref.DIGESTS[case]
        or saved['previous_wall_sha256'] != WALLS
    ):
        raise ValueError('The restriction receipt belongs to a different study')
    return saved


def matches_saved(current: object, saved: object) -> bool:
    """Compare complete wall evidence in JSON, where atom index keys become strings."""
    return json.loads(json.dumps(current, allow_nan=False)) == saved


def replay_masks(layer: dict, exits: dict, links: dict, opening: int) -> list[dict]:
    """Remove named portals before coalescing parallel edges and never walk via the ocean."""
    lows = layer['low_passes']
    expected = {k: ['low_left', 'low_right'] for k in lows}
    expected['upper'] = ['high_left', 'high_right']
    for side in SIDES:
        expected[side] = [f'low_{side}', f'high_{side}']
    physical = {
        key: [opening] if part['physical_exit_witnesses'] else []
        for key, part in layer['sectors'].items()
    }
    if links != expected or exits != physical:
        raise ArithmeticError('Incomplete crossing or physical opening incidence')
    out = []
    for domain in ('hull', 'cap'):
        nodes = [k for k in exits if domain == 'hull' or k.startswith('low_')]
        choices = lows + (['upper'] if domain == 'hull' else [])
        for count in range(len(choices) + 1):
            for blocked in combinations(choices, count):
                adj: dict[str, set[str]] = {k: set() for k in nodes}
                for name, (a, b) in links.items():
                    if name not in blocked and a in adj and b in adj:
                        adj[a].add(b)
                        adj[b].add(a)
                groups = _partition(adj, nodes)
                openings = [sorted({i for k in g for i in exits[k]}) for g in groups]
                available = [k for k in choices if k not in blocked]
                # Each admitted band has an independent route. The analytic
                # divider exhausts all possible crossings even if none survive.
                reachable = domain == 'hull' or bool(layer['windows_nm'])
                if len(groups) != (1 if available else 2) or any(
                    bool(o) != reachable for o in openings
                ):
                    raise ArithmeticError('Partition disagrees with passage or escape')
                out.append(
                    dict(
                        domain=domain,
                        blocked=list(blocked),
                        crossings=available,
                        connected=len(groups) == 1,
                        components=groups,
                        opening_ids=openings,
                    )
                )
    return out


def _point(xyz):
    return puw.quantity(list(map(F, xyz)), 'nm')


def _check_query(report, topo, parent, key):
    if (
        report['feature_id'] != parent.feature_id
        or report['component_key'] != parent.component_key
        or report['result_key'] != key
        or report['source_attribution'] != topo.dfnd.attribution
        or not report['scientific_attribution']['references']
    ):
        raise ArithmeticError('Missing parent identity or query attribution')


def _read_sectors(joint, layer, oid):
    cap = F(layer['cap_nm'])
    planes = joint['planes']
    z, x = [
        next(i for i, p in enumerate(planes) if p['normal'][axis] > 0)
        for axis in (2, 0)
    ]
    if (
        len(planes) != 2
        or z == x
        or F(planes[z]['offset_nm']) != planes[z]['normal'][2] * cap
        or F(planes[x]['offset_nm'])
        or joint['status'] != 'separating'
        or len(planes[x]['blocked_patch_witnesses_nm']) != 1
        or len(planes[z]['blocked_patch_witnesses_nm']) != layer['clipped']['regions']
    ):
        raise ArithmeticError('Unexpected divider or horizontal section')
    names = {}
    parts = {}
    for i, part in joint['parts'].items():
        band = 'low' if part['sector'][z] < 0 else 'high'
        side = 'left' if part['sector'][x] < 0 else 'right'
        name = f'{band}_{side}'
        bounds = _bounds(part['volume_interval'], 'nm**3')
        target = layer['sectors'][name]['volume_nm3']
        if (
            name in parts
            or not _overlap(bounds, target)
            or not ref.REQUEST.satisfied(*bounds)
        ):
            raise ArithmeticError('A sector changed its extent or volume')
        names[i] = name
        parts[name] = dict(
            id=i, opening_ids=part['opening_ids'], volume_nm3=list(map(str, bounds))
        )
    remaining = joint['remaining_components']
    if sorted(g['part_ids'] for g in remaining) != [[i] for i in sorted(names)] or any(
        g['opening_ids'] != parts[names[g['part_ids'][0]]]['opening_ids']
        for g in remaining
    ):
        raise ArithmeticError('Blocking all patches did not preserve the four pieces')
    links = {}
    portal_ids = {}
    for pid, portal in joint['portals'].items():
        a, b = [names[i] for i in portal['part_ids']]
        # A witness may lie on both planes. The sector signs identify
        # which side of their intersection supports the portal.
        if portal['plane_id'] == z:
            label = a.split('_')[1]
        elif a.startswith('high_'):
            label = 'upper'
        else:
            y = F(portal['witness_nm'][1])
            if not y:
                raise ArithmeticError('The middle atom excludes the low divider axis')
            label = 'north' if y > 0 else 'south'
        if label in links or not portal['blocked']:
            raise ArithmeticError('Unexpected repeated or unselected portal')
        links[label] = [a, b]
        portal_ids[label] = pid
    masks = replay_masks(
        layer, {k: p['opening_ids'] for k, p in parts.items()}, links, oid
    )
    return dict(
        cap_nm=layer['cap_nm'],
        partition_key=joint['partition_key'],
        parts=parts,
        links=links,
        portal_ids=portal_ids,
        masks=masks,
    )


def _check_layer(row, layer):
    gaps = row['separators']['middle']['gaps']
    groups = [[0, 1]] if layer['low_passes'] else [[0], [1]]
    names = []
    for gap in gaps:
        x, y, z = map(F, gap['witness_nm'])
        if (
            x
            or not y
            or z != F(layer['cap_nm'])
            or gap['anchor_indices'] != [0, 1]
            or not gap['connects_opposite_anchors']
        ):
            raise ArithmeticError('Section gap lost the opposite basin')
        names.append('north' if y > 0 else 'south')
    if (
        F(row['plane_offset_nm']) != F(layer['cap_nm'])
        or sorted(names) != layer['low_passes']
        or any(row[k]['anchor_groups'] != groups for k in ('section', 'capped_volume'))
    ):
        raise ArithmeticError('The layer disagrees with the independent cap')


def _routes(topo, parent, key, reference, oid):
    routes = {}
    for name, proof in reference['routes'].items():
        path = puw.quantity([list(map(F, p)) for p in proof['points_nm']], 'nm')
        result = topo.get_feature_route_clearance(parent.feature_id, path)
        _check_query(result, topo, parent, key)
        bounds = _bounds(result['capacity_interval'], 'nm')
        lo, hi = map(F, proof['capacity_nm'])
        if (
            result['status'] != 'measured'
            or result['route_nm'] != proof['points_nm']
            or not bounds[0] <= lo <= hi <= bounds[1]
            or result['endpoint_opening_ids'] != [[], [oid] if name in SIDES else []]
        ):
            raise ArithmeticError(
                'A supplied path lost its capacity or original opening'
            )
        routes[name] = dict(
            capacity_nm=list(map(str, bounds)), ends=result['endpoint_opening_ids']
        )
    return routes


def _observe(model, checked, reference, backend: Literal['python', 'rust']):
    network = build_network(model)
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        backend=backend,
        workers=1,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    graph = data.dfn.region_graph
    _check_model(data, model)
    _incidence(graph, checked)
    _check_public(topo, graph)
    state, before = _state(topo, raw), topo.to_records()
    key = state['result_key']
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    (opening,) = graph['openings']
    oid = opening['id']
    fid = parent.feature_id
    floor = [a.source_id for a in model.atoms if not a.center[2]]
    wall = topo.get_feature_surface_passes(fid, floor, backend=backend)
    _check_query(wall, topo, parent, key)
    old = _read(base.CASE / 'public_surface_passes_v1.json.gz', WALLS)[
        'continuous_walls'
    ][reference['case']]
    for field in (
        'feature_id',
        'feature_type',
        'mesh_key',
        'passes',
        'basins',
        'first_join_height2_nm2',
    ):
        if not matches_saved(wall[field], old[field]):
            raise ArithmeticError(f'First surface pass changed at {field}')
    routes = _routes(topo, parent, key, reference, oid)
    horizontal, vertical = (0, 0, 1), (1, 0, 0)
    points = [[_point((x, 0, z)) for x in (-ref.UNIT, ref.UNIT)] for z in ref.HEIGHTS]
    query = topo.get_feature_layer_passage(
        fid,
        horizontal,
        points,
        lower_plane=_point((0, 0, 0)),
        separators={'middle': (_point((0, 0, 0)), vertical)},
        backend=backend,
    )
    _check_query(query, topo, parent, key)
    mouth = query['openings'][oid]['mouth_id']
    if mouth != wall['openings'][oid]['mouth_id'] or mouth is None:
        raise ArithmeticError('The hull opening lost its mouth')
    sections = [
        (_point(reference['routes'][k]['crossing_nm']), vertical)
        for k in ('north', 'south', 'upper')
    ]
    cut = topo.get_feature_joint_partition(fid, sections)
    _check_query(cut, topo, parent, key)
    if (
        cut['status'] != 'separating'
        or len(cut['blocked_portals']) != 1
        or [g['opening_ids'] for g in cut['remaining_components']] != [[oid], [oid]]
    ):
        raise ArithmeticError('The full plane should separate two open sides')
    results = []
    for layer, row, anchors in zip(
        reference['layers'], query['layers'], points, strict=True
    ):
        _check_layer(row, layer)
        joint = topo.get_feature_joint_partition(
            fid, sections + [(p, horizontal) for p in anchors], include_volumes=True
        )
        _check_query(joint, topo, parent, key)
        result = _read_sectors(joint, layer, oid)
        result['gaps'] = row['separators']['middle']['gaps']
        results.append(result)
    if state != _state(topo, raw) or before != topo.to_records():
        raise ArithmeticError('A query modified the original capture')
    return dict(
        parent=fid,
        mouth=mouth,
        opening=oid,
        state=state,
        passes=[p['xy_nm'] for p in wall['passes']],
        routes=routes,
        divider_key=cut['partition_key'],
        layers=results,
    )


def study(case: str, library: Path) -> dict:
    """Compare both strict backends and the held geometry without changing DFND."""
    if not __debug__:
        raise ValueError('Replay with Python assertions enabled')
    reference = ref.read(case)
    model, _, _ = sweep.fixture(case)
    checked = CheckedTopology(model, topology_certificate(model))
    if checked.result['certificate_sha256'] != reference['full']['topology_sha256']:
        raise ArithmeticError('The original hull changed')
    with patch.object(region_graph, '_load_installed_extension', return_value=None):
        python = _observe(model, checked, reference, 'python')
    with patch.object(
        region_graph, '_load_installed_extension', return_value=_load_extension(library)
    ):
        rust = _observe(model, checked, reference, 'rust')
    if python != rust:
        raise ArithmeticError('Backend mismatch in the passage experiment')
    return dict(
        schema='topomt.benchlab.pass-restrictions/1',
        case=case,
        reference_sha256=ref.DIGESTS[case],
        previous_wall_sha256=WALLS,
        backends=['python', 'rust'],
        **python,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=sweep.CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.case, args.rust_library))
