"""Replay one frozen geometry case in a fresh bounded Linux process."""

import argparse
import json
import resource
from hashlib import sha256
from pathlib import Path
from time import perf_counter, process_time
from zipfile import ZipFile

from devtools.reference_validator.edge_tasks import EdgeVerificationSession
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Model, record_digest
from devtools.reference_validator.verify import verify

EVIDENCE = Path(__file__).resolve().parents[2] / 'devguide/evidence'
ISLAND_SUMS = '8ffea7dc20eb794a5f50c76409df1d707ef2555baba3fa7c9a0f34ef5f1a1a6e'


def _read(raw: bytes, sha: str) -> dict:
    if sha256(raw).hexdigest() != sha:
        raise ValueError('Archived file digest mismatch')
    return json.loads(raw)


def _inputs(tag, index, island):
    if tag == 'island':
        if island is None:
            raise ValueError('Missing original island study directory')
        if index not in (0, 1):
            raise ValueError('Invalid island index')
        parent = island / 'void_with_island' / ('1_4', '2_2')[index]
        manifest = (island / 'SHA256SUMS').read_bytes()
        if sha256(manifest).hexdigest() != ISLAND_SUMS:
            raise ValueError('Island manifest digest mismatch')
        sums = {
            p: h
            for h, p in (
                line.split(maxsplit=1) for line in manifest.decode().splitlines()
            )
        }

        def item(key):
            path = parent / (key + '.json')
            return _read(path.read_bytes(), sums[str(path.relative_to(island))])

        return (
            'void_with_island/' + parent.name,
            item('model'),
            item('certificate'),
            item('verification'),
        )
    if tag not in ('analytic_panel', 'larger_systems'):
        raise ValueError('Unknown panel')
    root = EVIDENCE / ('reference_validator_' + tag + '_v1')
    tasks = json.loads((root / 'plan.json').read_text())['reads']
    if not 0 <= index < len(tasks):
        raise ValueError('Invalid panel index')
    task = tasks[index]
    with ZipFile(root / 'receiving.zip') as saved:
        protocol = _read(saved.read(task['protocol']), task['sha256'])

        def load(key):
            row = protocol['inputs'][key]
            return _read(saved.read(row['path']), row['sha256'])

        return task['name'], load('model'), load('certificate'), load('reference')


def run(tag: str, index: int, island: Path | None = None) -> dict:
    """Compare one saved proof to every archived field except runtime provenance.

    Parameters
    ----------
    tag, index
        Panel name and zero-based entry in its frozen reading order.
    island
        Verified original study directory for the two island probes.

    Returns
    -------
    dict
        Measured phases, Linux high-water RSS and scientific identity.

    Raises
    ------
    ValueError
        Input, verification or result mismatch.
    """
    start = perf_counter()
    cpu = process_time()
    name, raw, proof, ref = _inputs(tag, index, island)
    if tag == 'island':
        model = Model.from_record(
            raw, hull_limits=HullLimits(max_triangular_facets=244)
        )
    else:
        model = Model.from_record(raw)
    del raw
    loaded = perf_counter()
    if tag == 'island':
        actual = verify(model, proof)
        ready = perf_counter()
    else:
        session = EdgeVerificationSession(model, proof)
        del proof
        ready = perf_counter()
        session.advance(piece_budget=4096)
        actual = session.finish()
    end = perf_counter()
    ignore = {'verifier_files_sha256', 'python_version'}
    science = {k: v for k, v in actual.items() if k not in ignore}
    expected = {k: v for k, v in ref.items() if k not in ignore}
    if (
        record_digest(science) != record_digest(expected)
        or actual['verification_status'] != 'accepted'
    ):
        changed = [
            k
            for k in (set(ref) | set(actual)) - ignore
            if k not in ref or k not in actual or ref[k] != actual[k]
        ]
        raise ValueError(f'{name} differs from the frozen result in {changed}')
    return {
        'case': name,
        'input': model.digest,
        'science': record_digest(science),
        'load_s': round(loaded - start, 4),
        'geometry_s': round(ready - loaded, 4),
        'integration_s': round(end - ready, 4),
        'wall_s': round(end - start, 4),
        'cpu_s': round(process_time() - cpu, 4),
        'peak_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'pieces': actual.get('face_piece_count'),
        'components': actual['n_components'],
        'precision': actual['precision_status'],
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('tag', choices=['analytic_panel', 'larger_systems', 'island'])
    parser.add_argument('index', type=int)
    parser.add_argument('--island', type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.tag, args.index, args.island), sort_keys=True))
