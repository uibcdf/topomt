"""Separate access along a shelf from escape through the original hull opening."""

import argparse
from collections.abc import Mapping
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Any, Literal
from unittest.mock import patch

from devtools.benchlab import surface_shelf_to_core as shelf
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.well_collar import _bounds, build_network
from devtools.benchlab.wet_feature_baseline import _incidence
from devtools.reference_validator.model import point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.identity import (
    _digest,
    component_key,
    external_link_key,
    patch_support_key,
)

SOURCE = '844ea21b681c8f38d39e141f95dd3a3fdd1f2a1a1cea900dcb6e65383f5bdd9d'
PROTOCOL = '0512da2146532c789b366cb997efe823160a012ecc9ae81a5272e2710eecbf89'
CAP = 5 * shelf.UNIT / 4
HIGH = 3 * shelf.UNIT / 2


def wet_support(graph: dict, result_key: str) -> str:
    """Check the shelf's one component and opening before comparing across queries."""
    (component,) = graph['components']
    (opening,) = graph['openings']
    key = component_key(result_key, 'wet', component['support_key'])
    patches = (graph['patches'][i] for i in opening['patch_ids'])
    support = patch_support_key(
        sorted((sorted(p['atom_indices']), p['witness_nm']) for p in patches)
    )
    if component['component_key'] != key or opening[
        'external_link_key'
    ] != external_link_key(key, support):
        raise ArithmeticError(
            'The shelf component or opening belongs to another capture'
        )
    wet = {k: graph[k] for k in ('nodes', 'patches', 'seams')}
    wet['components'] = [{k: v for k, v in component.items() if k != 'component_key'}]
    wet['openings'] = [{k: v for k, v in opening.items() if k != 'external_link_key'}]
    return _digest('wet-support', wet)


def check_partition(cut: Mapping[str, Any], plane: F, opening: int) -> int:
    """Verify both remainders retain the one physical opening of the same parent."""
    parts = cut['parts']
    pid = cut['selected_portal']
    if (
        cut['status'] != 'separating'
        or len(parts) != 2
        or set(cut['portals']) != {pid}
        or sorted(cut['portals'][pid]['part_ids']) != sorted(parts)
        or {v['side'] for v in parts.values()} != {'negative', 'positive'}
    ):
        raise ArithmeticError('Expected a single separating portal')
    remaining = cut['remaining_components']
    if (
        len(remaining) != 2
        or sorted(c['part_ids'] for c in remaining) != [[i] for i in sorted(parts)]
        or any(c['opening_ids'] != [opening] for c in remaining)
    ):
        raise ArithmeticError('The original opening must reach both sides')
    for part in parts.values():
        # Each side is closed. A vertex on the plane can witness either
        # side. Separate vertical routes certify the strict interiors.
        x = F(part['witness_nm'][0])
        if (
            (x < plane and part['side'] != 'negative')
            or (x > plane and part['side'] != 'positive')
            or part['opening_ids'] != [opening]
        ):
            raise ArithmeticError('A part has the wrong side or exterior support')
    return pid


def geometry(case: str, probe: F) -> tuple[dict, dict, dict]:
    """Keep the original shelf and add a crossing above the cap and two direct exits."""
    model, source, shift = shelf._fixture(case, probe)
    ports, _, _, wall = shelf._geometry(case, model, source, shift)
    points = {'left': ports['middle']}
    if case == 'flat':
        # Test the old center itself and a separate free point over the filled site.
        original, _, _ = shelf._fixture('attached', probe)
        points['filled'] = shelf._lift(original, source, F(1), F(0))
        points['right'] = shelf._lift(model, source, F(1), F(0))
    else:
        points['right'] = ports['core']
    for side, y in (('north', F(1, 2)), ('south', F(-1, 2))):
        points[side] = shelf._lift(model, source, F(3, 4) + shift, y)
        if case != 'flat' and points[side] != ports['entrance_' + side]:
            raise ArithmeticError('The original station moved')
    left, right = points['left'], points['right']
    if (
        not left[0] < points['north'][0] == points['south'][0] < right[0]
        or max(points[s][2] for s in ('north', 'south')) > CAP
        or any(abs(a.center[2] - HIGH) <= a.radius + probe for a in model.atoms)
    ):
        raise ArithmeticError(
            'The high plane must clear both sheets above the entrances'
        )
    paths = {
        'crossing': [left, point((*left[:2], HIGH)), point((*right[:2], HIGH)), right]
    }
    for side in ('left', 'right'):
        start = points[side]
        name = side + '_exit'
        points[name] = point((*start[:2], 3 * shelf.UNIT))
        paths[name] = [start, points[name]]
    return points, paths, wall


def _reference(model, points, old):
    checked = CheckedTopology(model, topology_certificate(model))
    receipt = checked.result
    if (
        model.digest != old['model_sha256']
        or receipt['certificate_sha256'] != old['topology_certificate_sha256']
        or not receipt['topology_complete']
        or (receipt['n_components'], receipt['n_boundary_patches']) != (1, 1)
    ):
        raise ArithmeticError('Expected the original region and hull opening')
    (region,) = receipt['regions']
    (patch_id,) = region['boundary_patch_ids']
    locations = checked.query_anchors(anchors=points, pairs=[])['locations']
    for name, loc in locations.items():
        if (
            (loc['point_state'] == 'free') != (name != 'filled')
            or loc['region_id'] != (None if name == 'filled' else region['region_id'])
            or loc['boundary_patch_id']
            != (patch_id if name.endswith('_exit') else None)
        ):
            raise ArithmeticError('Changed exterior, entry or covered point')
    return checked


def _read_cut(
    model, points, paths, checked, policy: str, backend: Literal['python', 'rust']
) -> dict:
    network = build_network(model)
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency=policy,
        ),
        backend=backend,
        min_size=0,
        workers=1,
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    _incidence(graph, checked)
    _check_public(topo, graph)
    before = topo.to_records()
    state = _state(topo, raw)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    fid = parent.feature_id
    (opening,) = graph['openings']
    oid = opening['id']
    mouth = topo.get_feature_depth_profile(fid)['openings'][oid]['mouth_id']
    positions = {}
    for name, xyz in points.items():
        profile = topo.get_probe_access_profile(
            puw.quantity(list(xyz), 'nm'), backend=backend
        )
        (sample,) = profile['samples']
        if (
            tuple(map(F, profile['position_nm'])) != xyz
            or sample['result_key'] != state['result_key']
            or profile['hull'] != ('boundary' if name.endswith('_exit') else 'interior')
        ):
            raise ArithmeticError('The point moved or changed capture')
        if name == 'filled':
            if (
                sample['fit'] != 'overlap'
                or sample['access'] != 'excluded'
                or sample['feature_id'] is not None
            ):
                raise ArithmeticError('The former core must be excluded')
        elif (
            sample['feature_id'] != fid
            or sample['access'] != 'open'
            or sample['openings'] is None
            or list(sample['openings']) != [oid]
            or sample['openings'][oid]['mouth_id'] != mouth
        ):
            raise ArithmeticError('A station lost the original exterior connection')
        positions[name] = dict(
            xyz_nm=list(map(str, xyz)),
            hull=profile['hull'],
            access=sample['access'],
            fit=sample['fit'],
            feature_id=sample['feature_id'],
        )
    portals = []
    for side in ('north', 'south'):
        xyz = points[side]
        cut = topo.get_feature_section_partition(
            fid, puw.quantity(list(xyz), 'nm'), (1, 0, 0)
        )
        if (
            cut['result_key'] != state['result_key']
            or tuple(map(F, cut['position_nm'])) != xyz
        ):
            raise ArithmeticError('The interior station changed')
        portals.append(check_partition(cut, xyz[0], oid))
    if portals[0] != portals[1]:
        raise ArithmeticError('Both stations lie on one connected section')
    routes = {}
    for name, path in paths.items():
        proof = measure(model, path)
        route = topo.get_feature_route_clearance(
            fid, puw.quantity([list(p) for p in path], 'nm')
        )
        endpoints = [[], [oid] if name.endswith('_exit') else []]
        if (
            not proof['clear']
            or route['status'] != 'measured'
            or route['result_key'] != state['result_key']
            or route['endpoint_opening_ids'] != endpoints
            or route['route_nm'] != proof['points_nm']
        ):
            raise ArithmeticError(
                'The crossing or a separate exit lost clearance or ownership'
            )
        lo, hi = _bounds(route['capacity_interval'], 'nm')
        a, b = map(F, proof['capacity_nm'])
        if not model.probe < lo <= a <= b <= hi:
            raise ArithmeticError('Route capacity differs from the exact all-atom path')
        routes[name] = dict(
            points_nm=proof['points_nm'],
            capacity_nm=proof['capacity_nm'],
            endpoint_opening_ids=endpoints,
        )
    if before != topo.to_records() or _state(topo, raw) != state:
        raise ArithmeticError('The section changed the parent')
    return dict(
        graph=state,
        wet_support=wet_support(graph, state['result_key']),
        parent=fid,
        family=parent.feature_type,
        opening=oid,
        mouth=mouth,
        positions=positions,
        selected_portals=portals,
        remaining_openings=[c['opening_ids'] for c in cut['remaining_components']],
        routes=routes,
    )


def study(case: str, library: Path) -> dict:
    """Verify the shelf partition and its two exits at both reserved radii."""
    if (
        not __debug__
        or sha256((shelf.CASE / 'entrance_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Use assertions and the original shelf protocol')
    archive = _read(shelf.CASE / 'shelf_to_core_v1.json.gz', SOURCE)
    native = _load_extension(library)
    rows = []
    for probe, old in zip(shelf.PROBES, archive['cases'][case], strict=True):
        model, _, _ = shelf._fixture(case, probe)
        points, paths, wall = geometry(case, probe)
        if wall != old['wall_reach']:
            raise ArithmeticError('The registered wall-layer control changed')
        checked = _reference(model, points, old)
        graphs = {}
        for policy in ('face', 'positive_area'):
            with patch.object(
                region_graph, '_load_installed_extension', return_value=None
            ):
                row = _read_cut(model, points, paths, checked, policy, 'python')
            with patch.object(
                region_graph, '_load_installed_extension', return_value=native
            ):
                rust = _read_cut(model, points, paths, checked, policy, 'rust')
            if row != rust:
                raise ArithmeticError('The strict backends disagree on shelf access')
            graphs[policy] = row.pop('graph')
            if policy == 'face':
                base = row
                if graphs[policy]['result_key'] != old['result_key']:
                    raise ArithmeticError('Original shelf capture changed')
            elif (
                base != row
                or graphs[policy]['dry_cells'] != graphs['face']['dry_cells']
            ):
                raise ArithmeticError(
                    'Wet support or dry cells changed with dry adjacency'
                )
        rows.append(
            dict(
                probe_nm=str(probe),
                model_sha256=model.digest,
                topology_sha256=old['topology_certificate_sha256'],
                graphs=graphs,
                wall=wall,
                **base,
            )
        )
        print(
            case,
            probe,
            base['parent'],
            base['mouth'],
            base['selected_portals'],
            base['remaining_openings'],
            flush=True,
        )
    return dict(
        schema='topomt.benchlab.shelf-entrance/1',
        protocol_sha256=PROTOCOL,
        source_sha256=SOURCE,
        case=case,
        probes=rows,
        backends=['python', 'rust'],
        length_unit='nm',
        wall_layer_nm=str(shelf.LAYER),
        cap_nm=str(CAP),
        crossing_height_nm=str(HIGH),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=shelf.CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--rust-library', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.case, args.rust_library))
