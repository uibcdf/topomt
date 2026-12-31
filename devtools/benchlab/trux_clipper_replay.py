"""Replay one isolated DFND clipping companion in a fresh Python process."""

import argparse
import json
import os
import platform
from contextlib import contextmanager
from dataclasses import asdict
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
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import record_digest
from topomt import pyunitwizard as puw
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery, region_graph

OWNER_SHA256 = '26806f30dd45bfe79dc81fc1f775f7597906a791f35720fbc411b044ab6fa61e'


@contextmanager
def _clipper(library: Path, owner_search: str | None):
    """Limit the process-wide diagnostic switch to one isolated replay."""
    if owner_search is None:
        yield _load_extension(library), {}
        return
    if owner_search not in ('bigint', 'fixed'):
        raise ValueError('Expected bigint or fixed for the #13 diagnostic')
    if sha256(library.read_bytes()).hexdigest() != OWNER_SHA256:
        raise ValueError('Unexpected T-Ruxy #13 diagnostic library digest')
    extension = _load_extension(library)
    counts: dict[str, list[int]] = {}
    initial = extension.cutoff_routes()
    extension.set_fixed_cutoff(owner_search == 'fixed')
    try:
        yield extension, counts
        final = extension.cutoff_routes()
        for j, field in enumerate(
            ('fallback_supports', 'fixed_supports', 'fixed_candidates')
        ):
            counts[field] = [b[j] - a[j] for a, b in zip(initial, final, strict=True)]
    finally:
        extension.set_fixed_cutoff(False)


def _public_registry_receipt(topo) -> dict:
    """Keep the physical match separate from the ordinals of one capture."""
    ids_by_support = {}
    memberships = {}
    contexts = {}
    for feature in topo.values():
        fid = feature.feature_id
        if feature.feature_type == 'mouth':
            (parent,) = topo.parents_of(fid)
            key = f'mouth:{parent.support_key}:{feature.external_link_support_key}'
        else:
            key = f'wet:{feature.support_key}'
        if key in ids_by_support:
            raise ArithmeticError('The public support cannot identify a unique feature')
        ids_by_support[key] = fid
        memberships[key] = dict(
            feature_type=feature.feature_type,
            atoms=list(map(int, feature.atom_indices)),
        )
        contexts[fid] = dict(
            component_id=feature.component_id,
            parents=sorted(topo.parents_of(fid, as_feature_ids=True)),
            support=asdict(topo.get_feature_spatial_support(fid)),
            opening_ordinals=[
                getattr(feature, name, None)
                for name in (
                    'external_link_id',
                    'face_ids',
                    'tetrahedron_ids',
                    'patch_ids',
                )
            ],
        )
    data = topo.dfnd
    parameters = data.dfn.parameters
    banks = [bank.raw_record['dry_edges'] for bank in data.dfn.components.dry]
    return dict(
        feature_id_by_support=ids_by_support,
        source_membership_sha256=record_digest(memberships),
        registry_order_sha256=record_digest(topo.to_records()),
        context_sha256=record_digest(contexts),
        bank_dry_order_sha256=record_digest(banks),
        result_key=parameters['result_key'],
        provider=data.mesh_config.triangulation_provider,
        provider_info=parameters.get('triangulation_provider_info'),
    )


def _dry_support_order(network, rows: list[dict]) -> dict[str, str]:
    """Resolve dry edge endpoints and faces in the input atom index space."""
    atom_ids = network.atom_indices_map
    cells = [tuple(sorted(map(int, cell))) for cell in atom_ids[network.tetra_atoms]]
    by_support = []
    for row in rows:
        source = cells[row['source_tetrahedron_id']]
        target = cells[row['target_tetrahedron_id']]
        face = tuple(sorted(int(atom_ids[i]) for i in row['face_atoms_local']))
        if set(face) != set(source).intersection(target):
            raise ArithmeticError('Dry contact lost its shared source-atom face')
        by_support.append((min(source, target), max(source, target), face))
    return dict(
        ordered_sha256=record_digest(by_support),
        sorted_sha256=record_digest(sorted(by_support)),
    )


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
    public_readback: bool = False,
    owner_search: str | None = None,
) -> dict:
    """Collect phase times, peak process RSS and same-mesh agreement fingerprints."""
    import trux as trx

    original = DelaunayFlowNetwork._dry_face_edges
    builder = _dry_face_edges if reciprocal else original
    if owner_search and (provider != 'scipy' or reciprocal or not public_readback):
        raise ValueError(
            'The #13 replay requires SciPy, native dry order and public readback'
        )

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
        if public_readback:
            before = _public_registry_receipt(topo)
            if before != _public_registry_receipt(_restore(topo)):
                raise ArithmeticError(
                    'Saved public selection or native dry order changed'
                )
            (rows,) = dry_rows
            result['public_readback'] = before
            result['dry_support_order'] = _dry_support_order(network, rows)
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
            _clipper(library, owner_search) as (extension, routes),
            patch.object(region_graph, '_load_installed_extension', lambda: extension),
            patch.object(DelaunayFlowNetwork, '_dry_face_edges', measure_dry),
        ):
            if Path(extension.__file__).resolve() != library.resolve():
                raise RuntimeError('Unexpected native library for the replay')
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
    receipt = dict(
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
    if owner_search:
        receipt['owner_search'] = dict(mode=owner_search, arity=[2, 3, 4], **routes)
    return receipt


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('2pk4', '5cna', 'separated_gates'))
    parser.add_argument('provider', choices=('scipy', 'trux'))
    parser.add_argument('library', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reciprocal', action='store_true')
    parser.add_argument('--probe', type=float, help='Probe radius in nm')
    parser.add_argument('--public-readback', action='store_true')
    parser.add_argument(
        '--owner-search',
        choices=('bigint', 'fixed'),
        help='Select one arm of the isolated T-Ruxy #13 diagnostic',
    )
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh output path')
    data = replay(
        args.case,
        args.provider,
        args.library,
        args.reciprocal,
        probe=args.probe,
        public_readback=args.public_readback,
        owner_search=args.owner_search,
    )
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
