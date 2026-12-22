"""Profile the current strict query with both triangulators on pinned frames."""

import argparse
import gc
import json
import os
import platform
import resource
from collections import defaultdict
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter
from unittest.mock import patch
from zipfile import ZipFile

import scipy

from devtools.benchlab.trux_provider import (
    PDB_SHA,
    PROVIDERS,
    QUERY,
    SOURCE,
    _signature,
)
from devtools.benchlab.trux_receiving import CASES, ROOT, provenance
from topomt import delaunay_mesh
from topomt.dfnd import DelaunayFlowNetwork, DFNDMeshConfig, _trux, region_graph
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core._native_clipping import _load_installed_extension

SOURCES = (
    'devtools/benchlab/trux_phase_replay.py',
    'devtools/benchlab/trux_provider.py',
    'topomt/dfnd/graph.py',
    'topomt/dfnd/_trux.py',
    'topomt/dfnd/region_graph.py',
    'topomt/dfnd/api.py',
    'topomt/delaunay_mesh.py',
    'devtools/benchlab/rust_clipping/src/lib.rs',
    'devtools/benchlab/rust_clipping/src/planar.rs',
)


def _timed(fn, seconds, key):
    def wrapped(*args, **kwargs):
        start = perf_counter()
        try:
            return fn(*args, **kwargs)
        finally:
            seconds[key] += perf_counter() - start

    return wrapped


def _run(
    path, provider, trx, *, tie_policy='strict', query=QUERY, signature=_signature
):
    gc.collect()
    seconds: dict[str, float] = defaultdict(float)
    partitions = region_graph._cell_partitions

    def timed_partitions(*args, **kwargs):
        stream = partitions(*args, **kwargs)
        advance = _timed(next, seconds, 'local_partitions')
        while (item := advance(stream, None)) is not None:
            yield item

    calls = [
        (delaunay_mesh, 'Delaunay', 'triangulation'),
        (
            trx,
            'triangulate' if tie_policy == 'strict' else 'triangulate_with_report',
            'triangulation',
        ),
        (_trux, '_check_topology', 'validate_returned_tables'),
        (DelaunayFlowNetwork, '_rebuild_face_table', 'rebuild_tables'),
        (DelaunayFlowNetwork, '_rebuild_edge_table', 'rebuild_tables'),
        (DelaunayFlowNetwork, '_initialize_geometry', 'mesh_preparation'),
        (region_graph, '_build_region_graph', 'region_graph_total'),
    ]
    config = DFNDMeshConfig(triangulation_provider=provider, trux_tie_policy=tie_policy)
    with ExitStack() as scope:
        for owner, name, phase in calls:
            scope.enter_context(
                patch.object(owner, name, _timed(getattr(owner, name), seconds, phase))
            )
        scope.enter_context(
            patch.object(region_graph, '_cell_partitions', timed_partitions)
        )
        start = perf_counter()
        network = DelaunayFlowNetwork(str(path), **config.to_dict())
        prepared = perf_counter()
        raw = network.get_topography(query=query, backend='rust', workers=1)
        queried = perf_counter()
        topo = _topography_from_dfnd_result(str(path), network, raw)
        end = perf_counter()

    exclusive = dict(
        input_preparation=prepared - start - seconds['mesh_preparation'],
        triangulation=seconds['triangulation'],
        validate_returned_tables=seconds['validate_returned_tables'],
        rebuild_tables=seconds['rebuild_tables'],
        other_substrate=seconds['mesh_preparation']
        - seconds['triangulation']
        - seconds['validate_returned_tables']
        - seconds['rebuild_tables'],
        local_partitions=seconds['local_partitions'],
        wet_graph_assembly=seconds['region_graph_total'] - seconds['local_partitions'],
        other_strict_query=queried - prepared - seconds['region_graph_total'],
        public_projection=end - queried,
    )
    counts = dict(
        mesh_preparation=prepared - start,
        strict_query=queried - prepared,
        total=end - start,
    )
    if min(exclusive.values()) < 0 or not all(
        exclusive[k] > 0
        for k in ('triangulation', 'local_partitions', 'wet_graph_assembly')
    ):
        raise ArithmeticError('A timed phase is missing or overlaps another')
    active_table_work = {
        k for k in ('validate_returned_tables', 'rebuild_tables') if exclusive[k] > 0
    }
    expected = 'validate_returned_tables' if provider == 'trux' else 'rebuild_tables'
    if active_table_work != {expected}:
        raise ArithmeticError('The replay did not exercise the expected receiver route')
    return exclusive | counts, signature(network, raw, topo)


def _pairs(path, repetitions, trx):
    timings: dict[str, list[dict[str, float]]] = {p: [] for p in PROVIDERS}
    signatures: dict[str, list[dict]] = {p: [] for p in PROVIDERS}
    for repeat in range(repetitions):
        order = PROVIDERS if repeat % 2 == 0 else reversed(PROVIDERS)
        for provider in order:
            run, signature = _run(path, provider, trx)
            timings[provider].append(run)
            signatures[provider].append(signature)
            print(path.stem, provider, repeat + 1, round(run['total'], 3), flush=True)
    baseline = signatures['scipy'][0]
    return dict(
        timings_s=timings,
        medians_s={
            p: {k: median(r[k] for r in rows) for k in rows[0]}
            for p, rows in timings.items()
        },
        signatures=signatures,
        agreement={
            k: all(s[k] == v for rows in signatures.values() for s in rows)
            for k, v in baseline.items()
        },
    )


def replay(case: str, repetitions: int) -> dict:
    """Compare one prepared frame without modifying the loaded providers."""
    import trux as trx

    clipper = _load_installed_extension()
    if clipper is None or clipper.__file__ is None:
        raise RuntimeError('The replay needs the current Rust clipping companion')
    clipping_binary = Path(clipper.__file__)
    with TemporaryDirectory(prefix='frame-') as directory:
        if case == '2pk4':
            with ZipFile(SOURCE) as archive:
                pdb = archive.read('2pk4.pdb')
            path = Path(directory) / '2pk4.pdb'
            path.write_bytes(pdb)
            expected = PDB_SHA
        else:
            source, expected = CASES[case]
            path = ROOT / source
        pdb_sha = sha256(path.read_bytes()).hexdigest()
        if pdb_sha != expected:
            raise ValueError(f'Changed prepared source for {case}')
        report = _pairs(path, repetitions, trx)
    return dict(
        schema='topomt.benchlab.trux-phase-replay/1',
        case=case,
        source_sha256=pdb_sha,
        trux=provenance(trx),
        scipy=scipy.__version__,
        python=platform.python_version(),
        clipper_sha256=sha256(clipping_binary.read_bytes()).hexdigest(),
        sources={p: sha256((ROOT / p).read_bytes()).hexdigest() for p in SOURCES},
        query=QUERY.to_dict(),
        cpu_affinity=sorted(os.sched_getaffinity(0)),
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        **report,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('2pk4', '5cna'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--repetitions', type=int, default=3)
    args = parser.parse_args()
    if args.repetitions < 1 or args.output.exists():
        parser.error('Use one or more pairs and a fresh output path')
    data = replay(args.case, args.repetitions)
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
    if not all(data['agreement'].values()):
        raise SystemExit(f'Disagreements recorded in {args.output}')
