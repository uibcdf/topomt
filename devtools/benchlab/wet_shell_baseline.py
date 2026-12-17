"""Replay the molecular shells and a reporting cutoff against checked power cells."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path
from time import perf_counter

import molsysmt as msm
import numpy as np

from devtools.benchlab.ball_study import quantity
from devtools.benchlab.catalog_topology import ROOT, STUDIES
from devtools.benchlab.wet_feature_baseline import _molecular_model, _observe
from devtools.reference_validator.model import Model, decode_point
from devtools.reference_validator.power_cells import _assemble, _availability
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw

ARCHIVE = STUDIES / 'artifacts/wet_shell_baseline_v1.json.gz'
PARENT = STUDIES / 'closed_shell/artifacts/closed_shell_v1'
HINTS = ROOT / 'devguide/evidence/reference_validator_remaining_topology_v1'
PDB_SHA256 = 'e77ad9034389008e5b9ed7d5e05403b9add397f1cae596c470c4c303fca8f3be'
INPUT_SHA256 = {
    'closed_shell': 'ef19995751b2df58c8b1556011f74fa4774e924b9cd499138b8741988b650157',
    'shell_with_opening': '3a62da60d3812707f254d7a393f61e9f2f241fa103a9a546afa2d12d1d2b4b77',
}
MODEL_SHA256 = {
    'closed_shell': '3eb6b2a69edbfce9a6a1427ef6185c42e9838bd9df121a69a47bcd4da458d0e3',
    'shell_with_opening': '68c300f947eac37c04e816aefd6e2c831002cde7ab6a3c1053b48ea01e6d1de0',
}
OPENINGS = {'closed_shell': [0], 'shell_with_opening': [1]}


def _input(case: str) -> dict:
    source = STUDIES / case / 'artifacts' / f'{case}_v1/input.json'
    data = source.read_bytes()
    if sha256(data).hexdigest() != INPUT_SHA256[case]:
        raise ValueError(f'Changed {case} input')
    return json.loads(data)


def receive(case: str) -> tuple[object, list[int], Model]:
    """Keep the original source numbering and replace the rounded PDB positions."""
    pdb = PARENT / 'input.pdb'
    if sha256(pdb.read_bytes()).hexdigest() != PDB_SHA256:
        raise ValueError('Changed parent topology')
    parent = _input('closed_shell')
    coords = quantity(parent['coordinates'], 'coordinates', 'nm')
    ids = list(range(72))
    if case != 'closed_shell':
        child = _input(case)
        ids = child['derivation']['parent_atom_indices']
        selected = quantity(child['coordinates'], 'coordinates', 'nm')
        if not np.array_equal(puw.get_value(coords)[ids], puw.get_value(selected)):
            raise ValueError('Shell positions differ from the selected parent')
    system = msm.convert(str(pdb), to_form='molsysmt.MolSys')
    msm.set(system, coordinates=coords[None])
    model = _molecular_model(system, 1.4, INPUT_SHA256[case], ids)
    if model.digest != MODEL_SHA256[case]:
        raise ValueError('Molecular shell model changed under the selected unit policy')
    return system, ids, model


def cell_hints(case: str) -> list[dict]:
    """Use the archived uniform-radius subdivision as a geometric proposal."""
    index = {'closed_shell': 2, 'shell_with_opening': 0}[case]
    profile = f'profile_{index}'
    path = HINTS / case / profile / 'receiving' / f'{case}_{profile}'
    return json.loads((path / 'certificate.json').read_bytes())['cells']


def verify_hints(model: Model, hints: list[dict]) -> CheckedTopology:
    """Rebuild availability and verify every proposed cell on the received model."""
    # Uniform atomic radii cancel in pairwise power bisectors. They still
    # enter the clearance test. Discard all old free flags and partitions.
    cells = []
    for atom, hint in zip(model.atoms, hints, strict=True):
        vertices = tuple(decode_point(p) for p in hint['vertices'])
        free, edges = _availability(model, atom, vertices, hint['edges'])
        cells.append(
            dict(
                atom_id=atom.source_id,
                support=hint['support'],
                vertices=hint['vertices'],
                edges=hint['edges'],
                free_vertices=free,
                free_edges=edges,
            )
        )
    return CheckedTopology(model, _assemble(model, cells))


def prepare(case: str) -> tuple[object, list[int], CheckedTopology]:
    """Check the reference before asking the molecular dispatcher for a result."""
    system, ids, model = receive(case)
    return system, ids, verify_hints(model, cell_hints(case))


def observe(case, system, ids, checked, backend) -> tuple[dict, dict]:
    """Collect one physical profile and, for the open shell, its filtered view."""

    def query(cutoff):
        result, timing, _ = _observe(
            case,
            1.4,
            OPENINGS[case],
            backend,
            system,
            checked,
            selection=ids,
            min_size=cutoff,
            source_key='input_sha256',
        )
        return result, timing

    row, costs = query(0)
    row['query'] = dict(
        method='dfnd',
        frame=0,
        selection=ids,
        radii_model='vdw',
        topology_sha256=PDB_SHA256,
        parent_sha256=INPUT_SHA256['closed_shell'],
        min_size=0,
        workers=1,
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
    )
    if case == 'shell_with_opening' and not row['errors']:
        filtered, costs['filtered'] = query(1000)
        filtered['min_size'] = 1000
        if filtered.pop('reference') != row['reference']:
            raise ValueError('The reporting filter changed the reference model')
        row['filtered'] = filtered
        if (
            filtered['witnesses'] != row['witnesses']
            or filtered['native']['components'] != row['native']['components']
            or filtered['native']['result_key'] != row['native']['result_key']
        ):
            filtered['errors'].append(
                'Changed physical result under a reporting filter'
            )
    return row, costs


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    record = {}
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        for name in OPENINGS:
            start = perf_counter()
            received = prepare(name)
            reference = perf_counter() - start
            row, times = observe(name, *received, args.backend)
            record[name] = row
            print(
                json.dumps(dict(case=name, unit='s', reference=reference, **times)),
                flush=True,
            )
            errors = row['errors'] or row.get('filtered', {}).get('errors')
            if errors:
                break
    with args.output.open('xb') as stream:
        payload = json.dumps(record, sort_keys=True, allow_nan=False).encode()
        stream.write(gzip.compress(payload, mtime=0))
    if errors:
        raise SystemExit(f'Baseline stopped at {name}. See {args.output}.')
