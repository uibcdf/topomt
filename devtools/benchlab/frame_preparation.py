"""Time a complete DFND query and fingerprint the substrate and both graph views."""

import argparse
import json
from contextlib import nullcontext
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

import topomt as tpm
from devtools.benchlab import protein_shared_faces as proteins
from devtools.benchlab import tube_shared_faces as tubes
from devtools.benchlab.rust_clipping import native_clipping
from topomt import pyunitwizard as puw


def _json_value(value):
    if isinstance(value, set):
        return sorted(value)
    if isinstance(value, (np.ndarray, np.generic)):
        return value.tolist()
    if puw.is_quantity(value):
        return [str(puw.get_unit(value)), np.asarray(puw.get_value(value)).tolist()]
    raise TypeError(f'Unsupported comparison field {type(value).__name__}')


def _digest(value):
    payload = json.dumps(
        value, sort_keys=True, separators=(',', ':'), default=_json_value
    )
    return sha256(payload.encode()).hexdigest()


def fingerprints(topography):
    """Record ordered binary arrays, complete raw output, promoted fields and links."""
    data = topography.dfnd
    net = data.network
    arrays = {}
    for prefix, source in [('network', net), ('mesh', net.mesh)]:
        for name, a in vars(source).items():
            if isinstance(a, np.ndarray):
                arrays[prefix + '.' + name] = (
                    a.dtype.str,
                    a.shape,
                    sha256(a.tobytes()).hexdigest(),
                )
    flags = net.face_intrusion_suspect_per_tet_face
    features = {
        fid: (
            type(feature).__name__,
            {k: v for k, v in vars(feature).items() if not k.startswith('_')},
            sorted(topography.parents_of(fid, as_feature_ids=True)),
        )
        for fid, feature in topography.items()
    }
    return dict(
        substrate_key=net.substrate_key,
        tetrahedra=net.n_tetrahedra,
        faces=len(net.unique_face_r_gates_map),
        suspect_incidences=int(flags.sum()),
        flags_sha256=sha256(flags.tobytes()).hexdigest(),
        substrate_sha256=_digest(
            [
                arrays,
                net.tetra_residence_kind,
                net.edge_faces,
                sorted(net.unique_face_r_gates_map.items()),
            ]
        ),
        raw_sha256=_digest(data.raw),
        public_sha256=_digest(features),
        dry_sha256=_digest([bank.raw_record for bank in data.dfn.components.dry]),
    )


def run(
    case,
    policy,
    *,
    repeats=1,
    rust_library=None,
    workers=1,
    intrusion_policy='flag_only',
):
    if repeats < 1 or (workers != 1 and rust_library is None):
        raise ValueError(
            'Use positive repetitions and a native library for native workers'
        )
    with TemporaryDirectory() as directory:
        if case in proteins.CASES:
            pdb, input_hash, selection, _ = proteins._pinned_pdb(case, directory)
            system = str(pdb)
            kwargs = dict(
                selection=selection, probe_radius=puw.quantity(1.4, 'angstroms')
            )
        else:
            profiles = {
                p['id']: p
                for p in tubes.read(tubes.CAPSULE / 'summary.json')['profiles']
            }
            profile = profiles[case]
            system, fixture, input_hash = tubes._fixture(profile)
            kwargs = dict(
                selection=fixture['source_atom_indices'],
                probe_radius=puw.quantity(profile['probe_angstroms'], 'angstroms'),
                epsilon=tubes.quantity(fixture['epsilon'], 'epsilon', 'nm'),
                min_size=0,
            )
        runs = []
        with (
            native_clipping(rust_library, workers=workers)
            if rust_library
            else nullcontext()
        ):
            expected = None
            for _ in range(repeats):
                start = perf_counter()
                topo = tpm.get_topography(
                    system,
                    method='dfnd',
                    backend='python',
                    connectivity_policy=policy,
                    gate_intrusion_policy=intrusion_policy,
                    **kwargs,
                )
                runs.append(
                    dict(
                        seconds=round(perf_counter() - start, 5),
                        peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
                    )
                )
                actual = fingerprints(topo)
                if expected is not None and actual != expected:
                    raise ValueError(
                        'Repeated queries changed the frame geometry or reported topography'
                    )
                expected = actual
                del topo
    return dict(
        case=case,
        input_sha256=input_hash,
        policy=policy,
        intrusion_policy=intrusion_policy,
        fingerprints=expected,
        runs=runs,
    )


def check_record(result, cases):
    """Require the recorded inputs, complete raw and promoted results and owner flags."""
    case = cases[result['case']]
    key = f'{result["policy"]}/{result["intrusion_policy"]}'
    expected = {**case['substrate'], **case['queries'][key]}
    if result['input_sha256'] != case['input_sha256']:
        raise ValueError(f'{result["case"]} input digest changed')
    for field, value in expected.items():
        if result['fingerprints'][field] != value:
            raise ValueError(
                f'{result["case"]} {key} differs from the recorded {field}'
            )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'case',
        choices=[
            *proteins.CASES,
            *(p['id'] for p in tubes.read(tubes.CAPSULE / 'summary.json')['profiles']),
        ],
    )
    parser.add_argument(
        '--policy', choices=['local_capacity', 'shared_faces'], default='shared_faces'
    )
    parser.add_argument(
        '--intrusion-policy',
        choices=['flag_only', 'block_suspect'],
        default='flag_only',
    )
    parser.add_argument('--repeats', type=int, default=1)
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument(
        '--check', action='store_true', help='compare with the pinned frame study'
    )
    kwargs = vars(parser.parse_args())
    check = kwargs.pop('check')
    result = run(**kwargs)
    if check:
        record = (
            proteins.ROOT
            / 'devguide/DFND/corrections/frame_preparation_2026_12_03.json'
        )
        check_record(result, tubes.read(record)['cases'])
    print(json.dumps(result, sort_keys=True))
