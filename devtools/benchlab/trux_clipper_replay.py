"""Replay one isolated DFND clipping companion in a fresh Python process."""

import argparse
import json
import os
import platform
from fractions import Fraction
from hashlib import file_digest, sha256
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch
from zipfile import ZipFile

import scipy

from devtools.benchlab.frame_preparation import fingerprints
from devtools.benchlab.rust_clipping import _load_extension
from devtools.benchlab.trux_phase_replay import _run
from devtools.benchlab.trux_provider import PDB_SHA, SOURCE, _signature
from devtools.benchlab.trux_receiving import CASES, ROOT, provenance
from devtools.reference_validator.model import record_digest
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, region_graph


def _dry_face_edges(network, dry, permeable):
    """Reconstruct ordered dry-face records from the stored reciprocal slots."""
    source, target = network.sources, network.targets
    side, back = network.edge_source_faces, network.edge_target_faces
    selected = (
        dry[source] & dry[target] & ~permeable[source, side] & ~permeable[target, back]
    )
    source, target, side, back = (
        array[selected] for array in (source, target, side, back)
    )
    face_ids = network.face_ids_per_tet_face[source, side].tolist()
    face_atoms = network.face_atom_keys_per_tet_face[source, side].tolist()
    return [
        {
            'source_tetrahedron_id': i,
            'target_tetrahedron_id': j,
            'source_face_index': s,
            'target_face_index': b,
            'face_id': face_id,
            'face_atoms_local': atoms,
        }
        for i, j, s, b, face_id, atoms in zip(
            source.tolist(),
            target.tolist(),
            side.tolist(),
            back.tolist(),
            face_ids,
            face_atoms,
            strict=True,
        )
    ]


def replay(
    case: str,
    provider: str,
    library: Path,
    reciprocal: bool,
    *,
    probe: float | None = None,
) -> dict:
    """Collect phase times, peak process RSS and same-mesh agreement fingerprints."""
    import trux as trx

    original = DelaunayFlowNetwork._dry_face_edges
    builder = _dry_face_edges if reciprocal else original
    extension = _load_extension(library)
    if Path(extension.__file__).resolve() != library.resolve():
        raise RuntimeError('Unexpected native library for the replay')

    dry_rows = []
    dry_seconds = 0.0
    rss_before_fingerprint = 0

    def measure_dry(network, dry, permeable):
        nonlocal dry_seconds
        start = perf_counter()
        rows = builder(network, dry, permeable)
        dry_seconds += perf_counter() - start
        dry_rows.append(rows)
        return rows

    def compare(network, raw, topo):
        nonlocal rss_before_fingerprint
        rss_before_fingerprint = getrusage(RUSAGE_SELF).ru_maxrss
        result = dict(normalized=_signature(network, raw, topo))
        result['exact'] = fingerprints(topo)
        if case == 'separated_gates':
            points = [
                puw.quantity([x, 0, Fraction(3, 20)], 'nm')
                for x in (Fraction(-2, 5), Fraction(2, 5))
            ]
            result['passage'] = topo.get_point_passage(*points, backend='rust')[
                'status'
            ]
        return result

    with TemporaryDirectory(prefix='trux-frame-') as directory:
        if case == '2pk4':
            with ZipFile(SOURCE) as archive:
                path = Path(directory) / '2pk4.pdb'
                path.write_bytes(archive.read('2pk4.pdb'))
            expected = PDB_SHA
        else:
            source, expected = CASES[case]
            path = ROOT / source
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Changed source bytes for {case}')
        query = DFNDQuery(
            probe_radius=0.14 if probe is None else probe,
            connectivity_policy='shared_faces',
            dry_adjacency='face',
        )
        tie_policy = (
            'symbolic' if case == 'separated_gates' and provider == 'trux' else 'strict'
        )
        with (
            patch.object(region_graph, '_load_installed_extension', lambda: extension),
            patch.object(DelaunayFlowNetwork, '_dry_face_edges', measure_dry),
        ):
            phases, signature = _run(
                path,
                provider,
                trx,
                tie_policy=tie_policy,
                query=query,
                signature=compare,
            )
    if len(dry_rows) != 1 or not 0 < dry_seconds <= phases['other_strict_query']:
        raise RuntimeError('The ordered dry-face builder was not measured once')
    with library.open('rb') as handle:
        native_sha = file_digest(handle, 'sha256').hexdigest()
    return dict(
        schema='topomt.benchlab.trux-clipper-replay/1',
        case=case,
        provider=provider,
        tie_policy=tie_policy,
        query=query.to_dict(),
        source_sha256=expected,
        clipper_sha256=native_sha,
        reciprocal=reciprocal,
        trux=provenance(trx),
        python=platform.python_version(),
        scipy=scipy.__version__,
        cpu_affinity=sorted(os.sched_getaffinity(0)),
        timings_s=phases | {'dry_face_rows': dry_seconds},
        peak_query_rss_kib=rss_before_fingerprint,
        ordered_dry_edges=len(dry_rows[0]),
        ordered_dry_sha256=record_digest(dry_rows[0]),
        signature=signature,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('2pk4', '5cna', 'separated_gates'))
    parser.add_argument('provider', choices=('scipy', 'trux'))
    parser.add_argument('library', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reciprocal', action='store_true')
    parser.add_argument('--probe', type=float, help='Probe radius in nm')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh output path')
    data = replay(
        args.case,
        args.provider,
        args.library,
        args.reciprocal,
        probe=args.probe,
    )
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
