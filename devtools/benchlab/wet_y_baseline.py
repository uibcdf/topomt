"""Check the three end openings and the public channel profile of the Y."""

import argparse
import gzip
import json
from fractions import Fraction
from math import isclose
from pathlib import Path
from time import perf_counter

import molsysmt as msm

from devtools.benchlab.catalog_topology import PDBS, STUDIES, read_reference
from devtools.benchlab.junction_walk import analyze_network
from devtools.benchlab.junction_walk_study import _crossings
from devtools.benchlab.wet_feature_baseline import _molecular_model, _observe
from devtools.reference_validator.model import Model, decode_point, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw

CASE = 'branched_tube_y'
PDB = PDBS[CASE]
ARCHIVE = STUDIES / 'artifacts/wet_y_baseline_v1.json.gz'
OPENINGS = {1.4: [1, 1, 1, 1, 1, 1, 3], 2.4: [3]}
AXES = {'east': (1, 0, 0), 'north': (0, 1, 0), 'west': (-1, 0, 0)}


def receive(radius: float) -> tuple[dict, Model]:
    """Bind the molecular input to its own archived center-hull reference."""
    record = read_reference(CASE)
    (source,) = [p for p in record['profiles'] if p['probe_angstroms'] == radius]
    system = msm.convert(str(PDB), to_form='molsysmt.MolSys')
    model = _molecular_model(system, radius, record['pdb_sha256'])
    if model.digest != source['center_hull_model_sha256']:
        raise ValueError('Changed Y molecular model or unit policy')
    return source, model


def _anchors(source):
    points = {k: decode_point(v['point']) for k, v in source['anchors'].items()}
    if points['junction'] != (0, 0, 0):
        raise ValueError('The Y reference junction must lie at the origin')
    for name, axis in AXES.items():
        if tuple((x > 0) - (x < 0) for x in points[name]) != axis:
            raise ValueError(f'Wrong axis for the {name} end')
    return points


def _reference(radius, directory):
    source, model = receive(radius)
    if directory is None:
        proof = topology_certificate(model)
    else:
        path = directory / str(radius).replace('.', '_') / 'certificate.json'
        proof = json.loads(path.read_bytes())
    checked = CheckedTopology(model, proof)
    if (
        directory is not None
        and checked.result['certificate_sha256'] != source['certificate_sha256']
    ):
        raise ValueError('Changed archived Y certificate')
    anchors = _anchors(source)
    locations = checked.query_anchors(anchors=anchors, pairs=[])['locations']
    for name, expected in source['anchors'].items():
        actual = locations[name]
        if (
            actual['point_state'] != 'free'
            or actual['region_id'] != locations['junction']['region_id']
            or actual['boundary_patch_id'] != expected['boundary_patch_id']
            or not segment_is_free(model, anchors['junction'], anchors[name])
        ):
            raise ValueError(f'Changed Y anchor or blocked path to {name}')
    return source, checked


def _boundaries(graph, checked):
    points = {
        str(p['id']): point([Fraction(x) for x in p['witness_nm']])
        for p in graph['patches']
        if p['on_hull']
    }
    locations = checked.query_anchors(anchors=points, pairs=[])['locations']
    return {k: v['boundary_patch_id'] for k, v in locations.items()}


def match_arms(public: list[dict], boundary: dict, source: dict) -> dict:
    """Follow each public opening through all its checked patches to an end."""
    _anchors(source)
    owners = {}
    for record in public:
        for opening in record.get('openings', []):
            patches = {boundary.get(str(i)) for i in opening['patch_ids']}
            if len(patches) != 1 or None in patches:
                raise ValueError('Opening crosses reference boundaries')
            (key,) = patches
            if key in owners:
                raise ValueError('Repeated physical opening')
            owners[key] = record, opening
    if len(owners) != source['reference_openings']:
        raise ValueError('Missing physical opening')
    arms = {}
    for name in AXES:
        key = source['anchors'][name]['boundary_patch_id']
        if key not in owners or owners[key][0]['type'] != 'channel':
            raise ValueError(f'Channel lost its {name} exit')
        parent, opening = owners[key]
        if opening['mouth_id'] not in parent['children']:
            raise ValueError(f'Unregistered mouth on the {name} end')
        arms[name] = dict(
            boundary_patch_id=key,
            feature_id=parent['id'],
            mouth_id=opening['mouth_id'],
            opening_id=opening['id'],
        )
    if (
        len({arm['feature_id'] for arm in arms.values()}) != 1
        or len({arm['mouth_id'] for arm in arms.values()}) != 3
    ):
        raise ValueError('The three ends require distinct mouths on one channel')
    return arms


def check_passage(public: list[dict], graph: dict, model: Model) -> dict:
    """Test all public hop counts and first exits on the original finite graph."""
    (channel,) = [p for p in public if p['type'] == 'channel']
    (comp,) = [
        c for c in graph['components'] if c['component_key'] == channel['source_id']
    ]
    field = channel.get('passage')
    mouths = {o['mouth_id']: o['id'] for o in channel['openings']}
    if not field or (
        field['feature_id'] != channel['id']
        or field['component_id'] != comp['id']
        or field['component_key'] != comp['component_key']
        or field['result_key'] != channel['result_key']
        or field['probe_radius_nm'] != float(model.probe)
        or field['distance_unit'] != 'interior_crossings'
        or field['jump_rule'] != 'uniform_per_free_crossing'
        or field['mouths'] != mouths
        or set(mouths) != set(channel['children'])
        or len(mouths) != 3
    ):
        raise ValueError('Mouth profile identity or exit set differs')

    # Use the independent BenchLab walk on these seam-free graphs. Each
    # free patch contributes once, including multiple patches at one mouth.
    edges, exits = _crossings(
        graph,
        dict(
            component_id=comp['id'],
            opening_ids=comp['opening_ids'],
            nearest_depth=comp['region_ids'],
        ),
    )
    walk = analyze_network(edges, exits)
    ids = walk['fine']['ids']
    neighbors: dict[int, set[int]] = {v: set() for v in ids}
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    regions = {r['id']: r for r in field['regions']}
    if (
        sorted(regions) != ids
        or len(field['regions']) != len(ids)
        or ids != channel['region_ids']
    ):
        raise ValueError('Channel profile dropped or duplicated a region')
    for i, v in enumerate(ids):
        node = graph['nodes'][v]
        row = regions[v]
        if (
            node['tetrahedron_id'] != row['tetrahedron_id']
            or node['witness_nm'] != row['witness_nm']
            or row['mouths'].keys() != mouths.keys()
        ):
            raise ValueError(f'Changed support or mouth set in region {v}')
        for mid, oid in mouths.items():
            route = row['mouths'][mid]
            # Check the shortest-path equation locally, without a second BFS.
            expected = (
                0
                if (v, oid) in exits
                else 1
                + min(regions[u]['mouths'][mid]['distance_hops'] for u in neighbors[v])
            )
            q = walk['fine']['q'][i][walk['openings'].index(oid)]
            if route['distance_hops'] != expected or not isclose(
                route['first_exit_probability'], q, abs_tol=1e-11, rel_tol=0
            ):
                raise ValueError(f'Passage mismatch at region {v} and mouth {mid}')
    return dict(
        regions=len(ids),
        region_mouth_pairs=len(ids) * len(mouths),
        interior_crossings=len(edges),
        absorbing_patches=len(exits),
        propagation_steps=walk['fine']['propagation_steps'],
    )


def audit(radius: float, backend: str, directory: Path | None) -> tuple[dict, dict]:
    """Check one probe and retain the observations even on a failed comparison."""
    start = perf_counter()
    source, checked = _reference(radius, directory)
    reference = perf_counter() - start
    row, costs, graph = _observe(
        CASE, radius, OPENINGS[radius], backend, str(PDB), checked
    )
    costs['reference'] = reference
    start = perf_counter()
    for name in ('arms', 'passage_checks'):
        try:
            if name == 'arms':
                row['boundary_by_patch'] = _boundaries(graph, checked)
                row[name] = match_arms(row['public'], row['boundary_by_patch'], source)
            else:
                row[name] = check_passage(row['public'], graph, checked.model)
        except ValueError as error:
            row['errors'].append(str(error))
            row['coverage'][name] = 'discrepancy'
        else:
            row['coverage'][name] = 'pass'
    costs['channel_checks'] = perf_counter() - start
    return row, costs


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    parser.add_argument('--certificates', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    profiles = []
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        for radius in OPENINGS:
            row, costs = audit(radius, args.backend, args.certificates)
            profiles.append(row)
            print(json.dumps(dict(radius_A=radius, unit='s', **costs)), flush=True)
            if row['errors']:
                break
    record = dict(
        schema='topomt.benchlab.wet-y-baseline/1',
        profiles=profiles,
        query=dict(
            method='dfnd',
            selection='all',
            frame=0,
            radii_model='vdw',
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
            min_size=0,
            workers=1,
        ),
    )
    with args.output.open('xb') as stream:
        payload = json.dumps(record, sort_keys=True, allow_nan=False).encode()
        stream.write(gzip.compress(payload, mtime=0))
    if row['errors']:
        raise SystemExit(f'Baseline stopped at {radius} Å. See {args.output}.')
