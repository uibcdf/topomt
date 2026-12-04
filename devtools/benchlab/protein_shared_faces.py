"""Replay strict DFND and optional local OpenCASTp on the pinned protein inputs."""

import argparse
import json
from collections import Counter, defaultdict
from collections.abc import Callable
from contextlib import nullcontext
from hashlib import sha256
from importlib.resources import files
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile

import numpy as np
import pyunitwizard as puw

import topomt as tpm
from devtools.benchlab.rust_clipping import native_clipping

ROOT = Path(__file__).resolve().parents[2]
# The original 1CRN file contains only the protein. 2LYZ also has 101 waters.
CASES = {
    '1crn': (
        '123b2f8cfb5d60f0d176aac05ff7938a007cc49a14308a24062de898489b9d44',
        'all',
        327,
    ),
    '2lyz': (
        '4ed087248c4344e1fac9a6d1c94b6c4cfcdec654c9f2a7c1909e6c5ce6ab82d1',
        'molecule_type == "protein"',
        1001,
    ),
}


def _digest(record):
    return sha256(
        json.dumps(record, sort_keys=True, separators=(',', ':')).encode()
    ).hexdigest()


def _opencastp_comparison(net, graph, probe_nm):
    from opencastp import analyze  # type: ignore[import-untyped]

    start = perf_counter()
    result = analyze(
        net.atom_coords,
        net.atom_radii,
        atom_indices=net.atom_indices_map,
        length_unit='nm',
        probe_radius=probe_nm,
        pocket_definition='literature',
        backend='python',
        workers=1,
    )
    elapsed = perf_counter() - start
    # The weighted and ordinary meshes use different local simplex numbers.
    # Compare carriers by their four original atom indices on the common input.
    by_atoms = defaultdict(set)
    for component in graph['components']:
        for tid in component['tetrahedron_ids']:
            by_atoms[tuple(graph['cells'][tid]['atom_indices'])].add(component['id'])
    rows = []
    for feature in result.features:
        tetrahedra = result.geometry.mesh.simplex_atom_indices[
            feature['tetrahedron_indices']
        ]
        supports = [
            tuple(sorted(map(int, result.geometry.atom_indices_map[vertices])))
            for vertices in tetrahedra
        ]
        shared = Counter(cid for atoms in supports for cid in by_atoms.get(atoms, ()))
        rows.append(
            dict(
                feature=feature['source_id'],
                mouths=feature['n_mouths'],
                tetrahedra=len(supports),
                shared_carriers_by_dfnd_component={
                    str(cid): n for cid, n in shared.items()
                },
            )
        )
    return dict(
        definition='literature', backend='python', seconds=elapsed, features=rows
    )


def _public_identities(topo):
    return sorted(
        (
            type(f).__name__,
            f.source_id,
            getattr(f, 'component_key', None),
            getattr(f, 'external_link_key', None),
            getattr(f, 'support_key', None),
        )
        for f in topo.features.values()
    )


def _pinned_pdb(system, directory):
    pdb_sha256, selection, atoms = CASES[system]
    resource = files('topomt.data').joinpath('CASTpFold_server', f'{system}.zip')
    with resource.open('rb') as handle, ZipFile(handle) as archive:
        source = archive.read(f'{system}.pdb')
    if sha256(source).hexdigest() != pdb_sha256:
        raise ValueError(f'The archived {system} PDB differs from the pilot input')
    pdb = Path(directory) / f'{system}.pdb'
    pdb.write_bytes(source)
    return pdb, pdb_sha256, selection, atoms


def run(
    system: str,
    rust_library: Path | None = None,
    compare_opencastp: bool = False,
    *,
    inspect_topography: Callable[[tpm.Topography], dict] | None = None,
    compare_workers: bool = False,
    worker_layout: str = 'contiguous',
    warm_runs: int = 1,
    native_workers: int = 1,
) -> dict:
    """Measure one whole protein and retain comparable scientific identities."""
    if native_workers != 1 and (rust_library is None or compare_workers):
        raise ValueError('Choose a native library and a single scheduling mode')
    with TemporaryDirectory() as directory:
        pdb, pdb_sha256, selection, atoms = _pinned_pdb(system, directory)
        with (
            native_clipping(rust_library, workers=native_workers)
            if rust_library
            else nullcontext()
        ):
            start = perf_counter()
            topo = tpm.get_topography(
                str(pdb),
                method='dfnd',
                backend='python',
                selection=selection,
                probe_radius=puw.quantity(1.4, 'angstroms'),
                connectivity_policy='shared_faces',
            )
            elapsed = perf_counter() - start
        serial_rss = getrusage(RUSAGE_SELF).ru_maxrss
        identities = _public_identities(topo)
        inspection = inspect_topography(topo) if inspect_topography else {}
        if compare_workers:
            from devtools.benchlab.dfn_frame_workers import measure

            def verify(candidate):
                if _public_identities(candidate) != identities:
                    raise ValueError(
                        'Worker partition changed a public feature identity'
                    )
                if inspect_topography and inspect_topography(candidate) != inspection:
                    raise ValueError('Worker partition changed the inspected geometry')

            frame_workers = measure(
                str(pdb),
                topo.dfnd.dfn.query,
                topo.dfnd.dfn.region_graph,
                rust_library,
                selection=selection,
                verify_topography=verify,
                layout=worker_layout,
                warm_runs=warm_runs,
            )
    net, graph = topo.dfnd.network, topo.dfnd.dfn.region_graph
    if len(net.atom_coords) != atoms:
        raise ValueError(f'Expected {atoms} heavy protein atoms from {system}')
    probe_nm = float(topo.dfnd.dfn.query.probe_radius)
    model = sha256()
    for array, dtype in (
        (net.atom_indices_map, '<i8'),
        (net.atom_coords, '<f8'),
        (net.atom_radii, '<f8'),
    ):
        model.update(np.ascontiguousarray(array, dtype=dtype).tobytes())
    report = dict(
        system=system,
        selection=selection,
        pdb_sha256=pdb_sha256,
        input_arrays_sha256=model.hexdigest(),
        atoms=len(net.atom_coords),
        probe_nm=probe_nm,
        clipping='rust' if rust_library else 'python',
        dfnd_seconds=elapsed,
        dfnd_peak_rss_kib=serial_rss,
        graph_sha256=_digest(graph),
        public_identities_sha256=_digest(identities),
        graph_counts={
            k: len(graph[k])
            for k in ('cells', 'nodes', 'patches', 'seams', 'components', 'openings')
        },
        cells_by_rule=graph['work']['cells_by_rule'],
        public_features=dict(Counter(row[0] for row in identities)),
        openings_by_component={
            c['id']: len(c['opening_ids']) for c in graph['components']
        },
    )
    report.update(inspection)
    if native_workers > 1:
        report['native_workers'] = native_workers
    if compare_workers:
        report['frame_workers'] = frame_workers
    if compare_opencastp:
        report['opencastp'] = _opencastp_comparison(net, graph, probe_nm)
    return report


def _check_record(report):
    record = ROOT / 'devguide/DFND/corrections/protein_pilot_2026_12_02.json'
    expected = json.loads(record.read_text())['systems'][report['system']]
    for field in (
        'pdb_sha256',
        'input_arrays_sha256',
        'probe_nm',
        'graph_sha256',
        'public_identities_sha256',
    ):
        if report[field] != expected[field]:
            raise ValueError(f'{report["system"]} differs from the recorded {field}')
    if 'dry_sha256' in report:
        dry_record = record.with_name('protein_dry_prefilter_2026_12_02.json')
        dry = json.loads(dry_record.read_text())['systems'][report['system']][
            'expected'
        ]
        for field in ('dry_sha256', 'dry_counts', 'scientific_graph_sha256'):
            if report[field] != dry[field]:
                raise ValueError(
                    f'{report["system"]} differs from the recorded {field}'
                )
    if (
        'opencastp' in report
        and report['opencastp']['features'] != expected['opencastp']['features']
    ):
        raise ValueError(f'{report["system"]} OpenCASTp carrier comparison changed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--system', choices=CASES, default='1crn')
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument(
        '--worker-layout',
        choices=('contiguous', 'spatial', 'shared'),
        default='contiguous',
    )
    parser.add_argument('--warm-runs', type=int, default=1)
    parser.add_argument(
        '--native-workers',
        type=int,
        default=1,
        help='run one native query with this many shared workers',
    )
    parser.add_argument('--opencastp', action='store_true')
    parser.add_argument(
        '--compare-workers',
        action='store_true',
        help='verify full wet/dry geometry and time two workers on the same protein frame',
    )
    parser.add_argument(
        '--check',
        action='store_true',
        help='check scientific fields against the dated pilot',
    )
    args = parser.parse_args()
    inspect = None
    if args.compare_workers or args.native_workers != 1:
        from devtools.benchlab.dry_prefilter import geometry_record

        inspect = geometry_record
    report = run(
        args.system,
        args.rust_library,
        args.opencastp,
        compare_workers=args.compare_workers,
        inspect_topography=inspect,
        worker_layout=args.worker_layout,
        warm_runs=args.warm_runs,
        native_workers=args.native_workers,
    )
    if args.check:
        _check_record(report)
    print(json.dumps(report, indent=2, sort_keys=True))
