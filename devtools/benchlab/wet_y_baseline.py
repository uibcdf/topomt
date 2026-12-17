"""Check the three end openings and the public channel profile of the Y."""

import argparse
import gzip
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import molsysmt as msm

from devtools.benchlab.catalog_topology import PDBS, STUDIES, read_reference
from devtools.benchlab.wet_feature_baseline import _molecular_model, _observe
from devtools.benchlab.wet_passage import check_passage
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
