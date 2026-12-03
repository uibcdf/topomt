"""Measure latency of a single strict DFN with two bounded geometry workers."""

from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from multiprocessing import get_context
from os import getpid
from resource import RUSAGE_SELF, getrusage
from time import perf_counter
from unittest.mock import patch

import topomt as tpm
from devtools.benchlab.rust_clipping import native_clipping
from topomt.dfnd import region_graph


def _block(atlas, tetrahedra, rust_library):
    with native_clipping(rust_library) if rust_library else nullcontext():
        rows = list(region_graph._cell_partitions(atlas, tetrahedra))
    return rows, set(atlas.supports), getpid(), getrusage(RUSAGE_SELF).ru_maxrss


def measure(
    system,
    query,
    reference,
    rust_library=None,
    *,
    selection='all',
    verify_topography=None,
):
    """Compare two complete public calls, including startup and warm-pool latency."""
    expected = {k: v for k, v in reference.items() if k != 'work'}
    results = []
    with ProcessPoolExecutor(max_workers=2, mp_context=get_context('spawn')) as pool:
        for state in ('cold', 'warm'):
            work = {}

            def partition(atlas, tetrahedra):
                split = (len(tetrahedra) + 1) // 2
                futures = [
                    pool.submit(_block, atlas, block, rust_library)
                    for block in (tetrahedra[:split], tetrahedra[split:])
                ]
                used = set()
                allocated = 0
                rss = {}
                for future in futures:
                    rows, supports, pid, rss_kib = future.result()
                    used.update(supports)
                    allocated += len(supports)
                    rss[pid] = rss_kib
                    yield from rows
                work.update(atlas=atlas, used=used, allocated=allocated, rss=rss)

            start = perf_counter()
            with (
                patch.object(region_graph, '_cell_partitions', partition),
                native_clipping(rust_library) if rust_library else nullcontext(),
            ):
                topo = tpm.get_topography(
                    system, method='dfnd', query=query, selection=selection
                )
            elapsed = perf_counter() - start
            actual = topo.dfnd.dfn.region_graph
            if expected != {k: v for k, v in actual.items() if k != 'work'}:
                raise ValueError('Single-frame worker partition changed the finite DFN')
            if {
                f.component_key
                for f in topo.features.values()
                if hasattr(f, 'region_ids')
            } != {c['component_key'] for c in reference['components']}:
                raise ValueError('Worker partition changed public promotion')
            if verify_topography is not None:
                verify_topography(topo)
            parent_cache = set(work['atlas'].supports)
            total = len(parent_cache) + work['allocated']
            distinct = len(parent_cache | work['used'])
            results.append(
                dict(
                    pool=state,
                    seconds=round(elapsed, 4),
                    workers=len(work['rss']),
                    distinct_supports=distinct,
                    repeated_support_builds=total - distinct,
                    peak_worker_rss_kib=sorted(work['rss'].values()),
                    peak_parent_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
                )
            )
    return results
