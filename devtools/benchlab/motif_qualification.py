"""Qualify the public motif queries on reserved independent synthetic controls."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import groupby
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import narrow_junction_arm as narrow
from devtools.benchlab import side_arm_study as side
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.corridor_path import _opening, measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_extent_audit import TUBE
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import decode_point, point, record_digest
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.identity import _digest

PROTOCOL = '77dc1f284867cd9413c575239af790da323894987fa77dbb7c4362973c5c1e23'
NARROW = 'ed1220f8b9cf5d11f227924e846a90b6997d6c979ce55bf1ef122e82674d724c'


def _state(topo, result):
    graph = topo.dfnd.dfn.region_graph
    wet = {k: graph[k] for k in ('nodes', 'components', 'openings', 'patches', 'seams')}
    return dict(
        result_key=topo.dfnd.dfn.parameters['result_key'],
        wet_key=_digest('wet', wet),
        dry_key=_digest('dry', result['dry']),
        dry_cells=[
            c['tetrahedron_id']
            for c in graph['cells']
            if not c['region_ids'] and c['rule'] != 'flat'
        ],
    )


def _capture(model, backend):
    start = perf_counter()
    network, result = native_result(model, backend=backend)
    detected = perf_counter()
    topo = _topography_from_dfnd_result(None, network, result)
    registered = perf_counter()
    parents = [f for f in topo.values() if f.feature_type != 'mouth']
    return (
        topo,
        result,
        parents,
        dict(detection_s=detected - start, registration_s=registered - detected),
    )


def _route(topo, parent, path, reference_model, timing):
    local_reference = measure(reference_model, path)
    start = perf_counter()
    value = topo.get_feature_route_clearance(
        parent.feature_id, puw.quantity([list(p) for p in path], 'nm')
    )
    timing['route_s'] = timing.get('route_s', 0) + perf_counter() - start
    if local_reference['clear'] != (value['status'] == 'measured'):
        raise ArithmeticError(
            'Public path check and independent segment reference disagree'
        )
    capacity = value['capacity_interval']
    if local_reference['clear']:
        lo, hi = [F(puw.get_value(b, to_unit='nm')) for b in capacity]
        ref_lo, ref_hi = map(F, local_reference['capacity_nm'])
        if max(lo, ref_lo) > min(hi, ref_hi):
            raise ArithmeticError(
                'The route capacity disagrees with its independent bound'
            )
    return dict(
        route_status=value['status'],
        route_reason=value['reason'],
        endpoints=value['endpoint_opening_ids'],
        reference_capacity_nm=local_reference['capacity_nm'],
    )


def qualify(*, backend: Literal['python', 'rust']) -> tuple[dict, dict]:
    """Check accepted behavior and report separate detection and analysis costs."""
    if (
        sha256(
            (narrow.CASE / 'motif_qualification_protocol.md').read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The qualification protocol changed')
    results, timings = {}, {}
    _, model, _, _, _ = narrow.fixture()
    preregistered = _read(narrow.CASE / 'observations_v1.json.gz', NARROW)
    ref = preregistered['reference']
    topo, original, (parent,), timing = _capture(model, backend)
    before = _state(topo, original)
    start = perf_counter()
    found = topo.get_feature_junction_candidates(parent.feature_id)
    timing['junction_s'] = perf_counter() - start
    graph = topo.dfnd.dfn.region_graph
    mouths = {
        k: _opening(graph, locate(topo.dfnd, point(tuple(map(F, v)))))
        for k, v in ref['tips_nm'].items()
    }
    if (
        model.digest != ref['model']
        or record_digest(graph)
        != preregistered['prediction']['baseline']['graph_sha256']
        or found['inference'] != preregistered['prediction']['baseline']['inference']
        or len(set(mouths.values())) != 3
        or set(mouths.values()) != set(found['openings'])
        or [r['degrees'] for r in found['topologies']] != [[3]]
        or before != _state(topo, original)
    ):
        raise ArithmeticError(
            'Narrowed-junction qualification differs from its controls'
        )
    results['narrow_junction_arm'] = before | dict(degrees=[[3]], opening_names=mouths)
    timings['narrow_junction_arm'] = timing

    model, _, _ = side.fixture('rejoined')
    path_reference = side._source(
        side.REJOINED / 'reference_v1.json', side.REF_SHA['rejoined']
    )
    topo, original, (parent,), timing = _capture(model, backend)
    before = _state(topo, original)
    if model.digest != path_reference['model_sha256'] or not all(
        path_reference['paths'].values()
    ):
        raise ValueError('Different rejoining-arm reference')
    certs = path_reference['path_certificates']
    paths = {k: [decode_point(p) for p in certs[k]['points']] for k in certs}
    direct = [p for p, _ in groupby(paths['west_east'])]
    rejoined = [
        p for p, _ in groupby(paths['distal_west'][::-1] + paths['distal_east'][1:])
    ]
    routes = {
        k: _route(topo, parent, p, model, timing)
        for k, p in (('direct', direct), ('rejoined', rejoined))
    }
    start = perf_counter()
    junction = topo.get_feature_junction_candidates(parent.feature_id)
    timing['junction_s'] = perf_counter() - start
    if (
        len(topo.dfnd.dfn.region_graph['openings']) != path_reference['openings']
        or routes['direct']['endpoints'] != routes['rejoined']['endpoints']
        or len(routes['direct']['endpoints']) != 2
        or junction['status'] != 'unavailable'
        or before != _state(topo, original)
    ):
        raise ArithmeticError('The public rejoining-arm controls disagree')
    results['rejoining_side_arm'] = before | dict(
        routes=routes, junction_status=junction['status']
    )
    timings['rejoining_side_arm'] = timing

    freeze = _read(tube.CASE / 'throat_volumes_v1.json.gz', TUBE)['cases'][
        'narrow_interval'
    ]
    results['near_closure'] = {}
    for stage in ('lower', 'upper'):
        model = replace(
            tube.parent.fixture('narrow_interval'), probe=F(freeze['probes_nm'][stage])
        )
        xyz = [point((x, 0, 0)) for x in (F(-3, 4), F(-1, 4), F(3, 4))]
        topo, original, parents, timing = _capture(model, backend)
        before = _state(topo, original)
        hit = locate(topo.dfnd, xyz[0])
        component = topo.dfnd.dfn.region_graph['components'][hit['component_id'] - 1]
        (left,) = [p for p in parents if p.component_key == component['component_key']]
        reading = _route(topo, left, xyz, model, timing)
        ref = freeze['meshes']['16']['states'][stage]['reference']['whole']
        if (
            len(parents) != ref['regions']
            or model.digest != ref['model_sha256']
            or len(topo.dfnd.dfn.region_graph['openings']) != ref['openings']
            or before != _state(topo, original)
        ):
            raise ArithmeticError('The near-threshold wet and dry controls disagree')
        results['near_closure'][stage] = (
            before | reading | dict(components=len(parents))
        )
        timings[f'near_closure_{stage}'] = timing

    return results, timings


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    cases, measurements = qualify(backend=args.backend)
    _write(
        args.output, dict(schema='topomt.benchlab.motif-qualification/1', cases=cases)
    )
    print(json.dumps(measurements, indent=2))
