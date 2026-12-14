"""Replay the registered straight passage and bend controls on strict DFNs."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import corridor_path as route
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import decode_point, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt._ackredit import attributed

PROTOCOL = '0b1f70a113501ec416fb6d40cb13db64dbb25b301f0f5b160eeddbcc8aacdf6e'
VOLUMES = '117ab97250e591b974397cc1aceec56a99e8c099f5fc44f9985023dc687d9b14'
BEND = '65e29de87726f571b0a92a938e8af7f96e428962db6fd457fe731254c514b6b2'
FOLLOW_UP = '0b8123c858cabb79c01526c9d1e73844ff252c18bf38f557686b57eb0589c417'


def _both_ways(model, data, path):
    row = route.trace(model, data, path)
    expected = [
        [
            dict(p, t=[str(1 - F(t)) for t in reversed(p['t'])])
            for p in reversed(segment)
        ]
        for segment in reversed(row['segments'])
    ]
    back = route.trace(model, data, path[::-1], expected=expected)
    if (
        None in row['openings']
        or len(set(row['openings'])) != 2
        or row['openings'] != back['openings'][::-1]
        or row['component'] != back['component']
        or any(
            row['metrics'][k] != back['metrics'][k]
            for k in ('capacity_nm', 'length_nm', 'tortuosity', 'atoms')
        )
    ):
        raise ArithmeticError('Inconsistent passage or endpoint ownership')
    return {k: row[k] for k in ('segments', 'openings', 'component')}


def _straight_state(model, saved, closed):
    tube._check_plane(model, closed)
    data = tube.native_data(model, backend='python')
    key = data.dfn.parameters['result_key']
    if model.digest != saved['model_sha256'] or key != saved['key']:
        raise ValueError('Input or strict graph changed')
    anchors = {
        k: point((x, 0, 0))
        for k, x in tube.parent._spec()['axial_landmarks_nm'].items()
        if k in ('left', 'right', 'throat')
    }
    ends = [anchors[side] for side in tube.SIDES]
    metrics = route.measure(model, ends)
    checked = CheckedTopology(model, topology_certificate(model))
    query = checked.query_anchors(anchors=anchors, pairs=[('left', 'right')])
    connected = query['pairs'][0]['connected']
    locations = query['locations']
    terminals = {locations[k]['boundary_patch_id'] for k in tube.SIDES}
    digest = query['topology_certificate_sha256']
    if (
        digest != saved['reference']['whole']['topology_sha256']
        or checked.result['n_components'] != 1 + closed
        or checked.result['n_boundary_patches'] != 2
        or None in terminals
        or len(terminals) != 2
        or connected == closed
        or metrics['clear'] != connected
        or (locations['throat']['point_state'] == 'free') != connected
    ):
        raise ArithmeticError('Route and independent partition disagree')
    record = dict(
        key=key, model_sha256=model.digest, topology_sha256=digest, connected=connected
    )
    graph = data.dfn.region_graph
    for side in tube.SIDES:
        loc = locate(data, anchors[side])
        opening = route._opening(graph, loc)
        if opening is None:
            raise ArithmeticError('Missing terminal opening')
        # An endpoint on an edge can touch other tetrahedra. Only patches
        # with a two-dimensional hull exit contribute terminal owners.
        owners = {
            i
            for j in graph['openings'][opening - 1]['patch_ids']
            for i in graph['patches'][j]['region_ids']
        }
        if owners != set(saved['terminals'][side]):
            raise ArithmeticError('Changed terminal incidence')
    if connected:
        record.update(_both_ways(model, data, ends))
        loc = locate(data, anchors['throat'])
        record['throat'] = dict(regions=loc['region_ids'], patches=loc['patch_ids'])
    attempts = route.opening_chords(model, data)
    if len(attempts) != int(connected):
        raise ArithmeticError('Unexpected number of two-opening components')
    for row in attempts:
        if row['status'] != 'accepted' or sorted(row['points_nm']) != sorted(
            metrics['points_nm']
        ):
            raise ArithmeticError('Opening proposal missed the supplied axis')
        row.pop('trace')
    record['inferred'] = attempts
    return metrics, record


def straight(name: str, source: dict) -> dict:
    """Recompute every registered probe with and without the buried sites."""
    frozen = _read(tube.CASE / 'throat_volumes_v1.json.gz', VOLUMES)['cases'][name]
    pred = source['paired']['prediction']
    probes = dict(
        zip(tube.STATES, [pred['samples'][0]['probe_nm'], *pred['bounds']], strict=True)
    )
    a, b = tube.parent.fixture(name), tube.ref.fixture(name)
    tube.ref.central_cell(b)
    if a.atoms != b.atoms[:16] or a.domain != b.domain or probes != frozen['probes_nm']:
        raise ValueError('Changed ring model or probe selection')
    results = {}
    for stage, probe in probes.items():
        meshes = {}
        measures = []
        for base in (a, b):
            sites = str(len(base.atoms))
            saved = frozen['meshes'][sites]['states'][stage]
            metrics, meshes[sites] = _straight_state(
                replace(base, probe=F(probe)), saved, stage == 'upper'
            )
            measures.append(metrics)
        if measures[0] != measures[1]:
            raise ArithmeticError('Buried sites changed a path measurement')
        results[stage] = dict(probe_nm=probe, metrics=measures[0], meshes=meshes)
    return results


def _distances(model, data):
    graph = data.dfn.region_graph
    results = []
    for component in graph['components']:
        if len(component['opening_ids']) != 2:
            continue
        row = route.distance_trials(model, graph, component)
        if row['selected'] is not None:
            trial = row['trials'][row['selected']]
            path = [point(list(map(F, p))) for p in trial['points_nm']]
            row.update(_both_ways(model, data, path))
            if (
                row['component'] != component['id']
                or row['openings'] != component['opening_ids']
            ):
                raise ArithmeticError('Wrong component or terminal pair')
        results.append(row)
    return results


def _matched_ends(model, data, route_row, supplied):
    """Change only the endpoints after selection, matching physical openings."""
    trial = route_row['trials'][route_row['selected']]
    path = [point(list(map(F, p))) for p in trial['points_nm']]
    endpoints = dict(
        zip(
            supplied['openings'],
            (supplied['metrics']['points_nm'][i] for i in (0, -1)),
            strict=True,
        )
    )
    for i, oid in zip((0, -1), route_row['openings'], strict=True):
        path[i] = point(list(map(F, endpoints[oid])))
    metrics = route.measure(model, path)
    if not metrics['clear']:
        return dict(metrics=metrics)
    return dict(metrics=metrics, **_both_ways(model, data, path))


def bent() -> dict:
    """Replay both supplied candidates and try the same opening proposal."""
    case = 'curved_tube_120'
    if (
        sha256((catalog.STUDIES / case / 'reference_v1.json').read_bytes()).hexdigest()
        != BEND
    ):
        raise ValueError('The bend reference changed')
    ref = catalog.read_reference(case)
    results = {}
    for profile in ref['profiles']:
        radius = float(profile['probe_angstroms'])
        model = catalog_hull_model(catalog.PDBS[case], ref, profile)
        topo = catalog.run(case, radius, backend='python')
        data = getattr(topo, 'dfnd')
        distance_routes = _distances(model, data)
        counts = catalog.inspect(topo, ref, profile)
        paths = {}
        for name, record in profile['checked_paths'].items():
            path = [decode_point(p) for p in record['points_nm']]
            metrics = route.measure(model, path)
            if metrics['segments_clear'] != record['segments_clear']:
                raise ArithmeticError('Bent tube segment decisions changed')
            paths[name] = dict(metrics=metrics)
            if metrics['clear']:
                paths[name].update(_both_ways(model, data, path))
        results[str(radius)] = dict(
            key=data.dfn.parameters['result_key'],
            model_sha256=model.digest,
            counts=counts,
            topology_sha256=profile['certificate_sha256'],
            paths=paths,
            inferred=route.opening_chords(model, data),
            distance_routes=distance_routes,
        )
        if distance_routes and distance_routes[0]['selected'] is not None:
            (chosen,) = distance_routes
            results[str(radius)]['matched_ends'] = _matched_ends(
                model, data, chosen, paths['bend']
            )
    return results


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Recheck the registered inputs and produce a portable study record."""
    if (
        sha256((tube.CASE / 'axial_path_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The path protocol changed')
    protocol = (
        Path(__file__).resolve().parents[2] / 'devguide/DFND/corridor_bend_protocol.md'
    )
    if sha256(protocol.read_bytes()).hexdigest() != FOLLOW_UP:
        raise ValueError('The distance protocol changed')
    return dict(
        schema='topomt.benchlab.axial-path/1',
        follow_up_sha256=FOLLOW_UP,
        protocol_sha256=PROTOCOL,
        volumes_sha256=VOLUMES,
        bend_sha256=BEND,
        straight={k: straight(k, v) for k, v in tube.sources().items()},
        bent=bent(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
