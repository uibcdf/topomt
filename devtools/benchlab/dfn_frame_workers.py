"""Measure bounded ways of sharing exact work within one strict DFN frame."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from contextlib import nullcontext
from itertools import combinations
from multiprocessing import get_context
from os import getpid
from resource import RUSAGE_SELF, getrusage
from threading import get_ident
from time import perf_counter
from unittest.mock import patch

import topomt as tpm
from devtools.benchlab.rust_clipping import native_clipping
from topomt.dfnd import region_graph


class _TimedBatches:
    """Measure native batch load on each thread, collecting results in input order."""

    def __init__(self, pool):
        self.pool = pool
        self.loads = Counter()

    def map(self, build, batches):
        def run(batch):
            start = perf_counter()
            supports = build(batch)
            return get_ident(), perf_counter() - start, supports

        for worker, elapsed, supports in self.pool.map(run, batches):
            self.loads[worker] += elapsed
            yield supports


def spatial_blocks(atlas, tetrahedra):
    """Bisect the longest axis of the cell centroids and retain source row IDs."""
    sums = [
        tuple(sum(atlas.xyz[i][d] for i in row) for d in range(3)) for row in tetrahedra
    ]
    if not sums:
        return [], []
    axis = max(
        range(3), key=lambda d: max(c[d] for c in sums) - min(c[d] for c in sums)
    )
    order = sorted(range(len(sums)), key=lambda i: sums[i][axis])
    half = (len(order) + 1) // 2
    return sorted(order[:half]), sorted(order[half:])


def shared_partitions(
    atlas, tetrahedra, *, build_batch=None, pool=None, batch_size=128, stats=None
):
    """Plan a bounded batch, build each requested support once, then emit mesh order."""
    if batch_size < 1:
        raise ValueError('batch_size must be positive')
    for start in range(0, len(tetrahedra), batch_size):
        plans, needed = [], {}
        for row in tetrahedra[start : start + batch_size]:
            ids = tuple(sorted(map(int, row)))
            planes = atlas.planes(ids)
            plan = atlas.region_plan(ids, planes) if planes else ('flat', None, ())
            rule, _, visible = plan
            plans.append((ids, planes, plan))
            if rule in ('flat', 'power_bound'):
                continue
            needed.update((f, None) for f in planes if f not in atlas.supports)
            if rule == 'spatial':
                needed[ids] = None
            for a, b in combinations(visible, 2):
                edge = tuple(sorted(set(a) & set(b)))
                if edge not in atlas.supports:
                    needed[edge] = None
        tick = perf_counter() if stats is not None else 0
        built = (
            {key: atlas._build(key) for key in needed}
            if build_batch is None
            else build_batch(atlas, needed, pool)
        )
        if stats is not None:
            stats['support_batch_seconds'] += perf_counter() - tick
            stats['boundary_calls'].update(k for k in needed if len(k) < 4)
        # Boundary supports can be requested in a later batch or on the hull.
        # An interior belongs to one tetrahedron and dies with this batch.
        atlas.supports.update((key, s) for key, s in built.items() if len(key) < 4)
        for ids, planes, plan in plans:
            rule, pieces = (
                atlas.resolve_plan(ids, planes, plan, built.get(ids))
                if planes
                else ('flat', [])
            )
            yield ids, planes, rule, pieces


def _block(atlas, tetrahedra, rust_library):
    with native_clipping(rust_library) if rust_library else nullcontext():
        original = atlas._build
        times = {}

        def timed(ids):
            start = perf_counter()
            support = original(ids)
            if len(ids) < 4:
                times[ids] = perf_counter() - start
            return support

        start = perf_counter()
        with patch.object(atlas, '_build', timed):
            rows = list(region_graph._cell_partitions(atlas, tetrahedra))
        seconds = perf_counter() - start
    return rows, times, getpid(), getrusage(RUSAGE_SELF).ru_maxrss, seconds


def _process_partitions(pool, layout, atlas, tetrahedra, rust_library, stats):
    start = perf_counter()
    half = (len(tetrahedra) + 1) // 2
    blocks = (
        (range(half), range(half, len(tetrahedra)))
        if layout == 'contiguous'
        else spatial_blocks(atlas, tetrahedra)
    )
    futures = [
        pool.submit(_block, atlas, tetrahedra[list(ids)], rust_library)
        for ids in blocks
    ]
    ordered = [None] * len(tetrahedra)
    times = {}
    repeated = []
    loads = []
    rss = {}
    for ids, future in zip(blocks, futures, strict=True):
        rows, elapsed, pid, rss_kib, seconds = future.result()
        for i, row in zip(ids, rows, strict=True):
            ordered[i] = row
        repeated.extend(elapsed[k] for k in times.keys() & elapsed.keys())
        for k, seconds_spent in elapsed.items():
            times.setdefault(k, seconds_spent)
        loads.append(seconds)
        rss[pid] = rss_kib
    stats.update(
        block_seconds=loads,
        worker_rss=rss,
        worker_times=times,
        duplicate_worker_seconds=sum(repeated),
        duplicate_worker_builds=len(repeated),
        dispatch_receive_seconds=perf_counter() - start,
    )
    return ordered


def measure(
    system,
    query,
    reference,
    rust_library=None,
    *,
    selection='all',
    verify_topography=None,
    layout='contiguous',
    warm_runs=1,
):
    """Time pool startup and repeated frames with the same source atom selection."""
    if layout not in ('contiguous', 'spatial', 'shared') or warm_runs < 1:
        raise ValueError(
            'Expected a supported two-worker layout and at least one warm run'
        )
    if layout == 'shared' and rust_library is None:
        raise ValueError(
            'The shared threaded layout requires the native atomic support kernel'
        )
    expected = {k: v for k, v in reference.items() if k != 'work'}
    results = []
    executor = (
        ThreadPoolExecutor(2)
        if layout == 'shared'
        else ProcessPoolExecutor(max_workers=2, mp_context=get_context('spawn'))
    )
    with executor as pool:
        for state in ['cold'] + ['warm'] * warm_runs:
            stats = {'support_batch_seconds': 0.0, 'boundary_calls': Counter()}
            threads = _TimedBatches(pool) if layout == 'shared' else None
            started = perf_counter()
            with (
                native_clipping(rust_library)
                if rust_library
                else nullcontext() as build_batch
            ):
                if layout == 'shared' and build_batch is None:
                    raise ValueError(
                        'The selected Rust extension lacks the atomic support kernel'
                    )

                def partitions(atlas, rows):
                    stats['atlas'] = atlas
                    if layout == 'shared':
                        return shared_partitions(
                            atlas,
                            rows,
                            build_batch=build_batch,
                            pool=threads,
                            stats=stats,
                        )
                    return _process_partitions(
                        pool, layout, atlas, rows, rust_library, stats
                    )

                original = region_graph.ProbeAtlas._build

                def count_late_build(atlas, ids):
                    if len(ids) < 4:
                        stats['boundary_calls'][ids] += 1
                    return original(atlas, ids)

                with (
                    patch.object(region_graph, '_cell_partitions', partitions),
                    patch.object(region_graph.ProbeAtlas, '_build', count_late_build)
                    if threads
                    else nullcontext(),
                ):
                    topo = tpm.get_topography(
                        system, method='dfnd', query=query, selection=selection
                    )
            elapsed = perf_counter() - started
            actual = topo.dfnd.dfn.region_graph
            if expected != {k: v for k, v in actual.items() if k != 'work'}:
                raise ValueError('Single-frame worker partition changed the finite DFN')
            if layout == 'shared' and actual['work'] != reference['work']:
                raise ValueError(
                    'Shared support construction changed serial work counts'
                )
            if {
                f.component_key
                for f in topo.features.values()
                if hasattr(f, 'region_ids')
            } != {c['component_key'] for c in reference['components']}:
                raise ValueError('Worker partition changed public promotion')
            if verify_topography is not None:
                verify_topography(topo)
            parent = set(stats['atlas'].supports)
            row = dict(
                pool=state,
                layout=layout,
                seconds=round(elapsed, 4),
                peak_parent_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
            )
            if layout == 'shared':
                calls = stats['boundary_calls']
                if set(calls) != parent or any(n != 1 for n in calls.values()):
                    raise ValueError('Each requested boundary must have a single owner')
                row.update(
                    workers=len(threads.loads),
                    native_thread_seconds=sorted(
                        round(v, 4) for v in threads.loads.values()
                    ),
                    distinct_supports=len(parent),
                    repeated_support_builds=calls.total() - len(parent),
                    support_batch_seconds=round(stats['support_batch_seconds'], 4),
                )
            else:
                worker_times = stats['worker_times']
                shared = parent & worker_times.keys()
                row.update(
                    workers=len(stats['worker_rss']),
                    distinct_supports=len(parent | worker_times.keys()),
                    repeated_support_builds=len(shared)
                    + stats['duplicate_worker_builds'],
                    repeated_worker_build_seconds=round(
                        stats['duplicate_worker_seconds']
                        + sum(worker_times[k] for k in shared),
                        4,
                    ),
                    block_seconds=[round(v, 4) for v in stats['block_seconds']],
                    dispatch_receive_seconds=round(
                        stats['dispatch_receive_seconds'], 4
                    ),
                    peak_worker_rss_kib=sorted(stats['worker_rss'].values()),
                )
            results.append(row)
    return results
