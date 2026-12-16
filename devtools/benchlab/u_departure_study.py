"""Measure first physical exits in nested slabs through the prescribed U."""

import argparse
from collections import defaultdict
from collections.abc import Callable
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from time import perf_counter

from devtools.benchlab import u_departure_reference as ref
from devtools.benchlab import u_section_reference as base
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.shape_study import locate
from devtools.benchlab.slab_exits import SlabExits
from devtools.benchlab.slab_reference import verify
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _Interval, _sqrt
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import dot, sub


def search(reached: Callable, openings: list, high: F) -> dict:
    """Find first-access brackets by monotonicity without assuming attainment."""
    zero = reached(F(0))
    if not set(openings) <= set(reached(high)):
        raise ValueError('Full hull missed an opening')
    bounds = {}
    for oid in openings:
        a, b = F(0), F(0) if oid in zero else high
        while b - a > F(1, 2**31):
            mid = (a + b) / 2
            if oid in reached(mid):
                b = mid
            else:
                a = mid
        bounds[oid] = (a, b)
    return bounds


def _graph(model, backend, owner):
    start = perf_counter()
    network, raw = native_result(model, backend=backend)
    topo = _topography_from_dfnd_result(None, network, raw)
    elapsed = perf_counter() - start
    data = getattr(topo, 'dfnd')
    graph = data.dfn.region_graph
    _check_model(data, model)
    _check_public(topo, graph)
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    depth = topo.get_feature_depth_profile(parent.feature_id)
    openings = [
        dict(id=k, mouth=o['mouth_id'], patches=list(o['patch_ids']))
        for k, o in depth['openings'].items()
    ]
    if (
        depth['result_key'] != owner['result_key']
        or depth['component_key'] != owner['component_key']
        or parent.feature_id != owner['parent_id']
        or parent.feature_type != owner['parent']
        or openings != owner['openings']
    ):
        raise ValueError('U parent or mouth changed')
    print(backend, 'DFND + Topography', round(elapsed, 5), flush=True)
    return data


def _measure(scan, stations, n, labels):
    p = next(iter(stations.values()))
    full = max(abs(dot(n, sub(v, p))) for v in scan.model.domain.vertices)
    norm = _sqrt(F(dot(n, n)), 128)

    @cache
    def query(width):
        return scan.cut(stations, n, width)

    sampled: set[F] = set()
    results: dict[str, dict] = {}
    for name in stations:
        bounds = search(
            lambda d: query(d)['reachable'][name], list(labels.values()), full
        )
        results[name] = {}
        for label, oid in labels.items():
            a, b = bounds[oid]
            sampled.update((a, b))
            d = _Interval(a, b) / norm
            results[name][label] = dict(
                offsets=[str(a), str(b)], distance_nm=[str(d.lower), str(d.upper)]
            )
    # The exact terminal level is a separate control, never a search seed.
    sampled.add(F(0))
    if n == (0, 0, 1):
        sampled.add(base.TOP - p[2])
    selected = {str(w): query(w) for w in sorted(sampled)}
    return dict(
        normal=list(n),
        results=results,
        checked=selected,
        calls=query.cache_info().misses,
    )


def _assess(solver, stations, record, expected, owner, labels):
    patches = {v: k for k, v in owner['checked_ids'].items()}
    n = tuple(record['normal'])
    for w, cut in record['checked'].items():
        verify(solver, stations, n, F(w), cut, patches)
    for name, p in stations.items():
        for key, r in record['results'][name].items():
            d, e = map(F, r['distance_nm'])
            lo, hi = map(F, expected[name][key]['distance_nm'])
            if not d <= lo <= hi <= e or e - d > F(1, 10**9):
                raise ValueError(f'Unmatched bracket at {name} for {key}')
            if lo == hi and (not lo or n == (0, 0, 1)):
                reached = record['checked'][str(lo)]['reachable'][name]
                if (labels[key] in reached) != expected[name][key]['attained']:
                    raise ValueError('Wrong attainment')


@attributed('geometry', route='benchlab', retain=False)
def survey() -> dict:
    """Separate native receiving, supplemental clipping and independent checking."""
    parent = _read(base.ROOT / 'devguide/evidence/dfnd_u_tilt_v1.json.gz', ref.PARENT)
    model = base.model('window')
    if model.digest != parent['model_sha256']:
        raise ValueError('Changed model')
    owner, labels = parent['owner'], parent['labels']
    data = _graph(model, 'rust', owner)
    other = _graph(model, 'python', owner)
    graph = data.dfn.region_graph
    if graph != other.dfn.region_graph:
        raise ValueError('Different strict graphs')

    def opening(p):
        oid = _opening(graph, locate(data, p))
        if oid is None:
            raise ValueError('Unassigned physical hull point')
        return oid

    planes: dict[tuple, dict] = defaultdict(dict)
    for key, (p, m) in ref.stations().items():
        n = (-m.numerator, 0, m.denominator)
        planes[n, dot(n, p)][key] = p
    start = perf_counter()
    scan = SlabExits(model, opening)
    print('power cells', round(perf_counter() - start, 5), flush=True)
    start = perf_counter()
    records = [
        _measure(scan, stations, n, labels) for (n, _), stations in planes.items()
    ]
    print(
        'slab search',
        sum(r['calls'] for r in records),
        round(perf_counter() - start, 5),
        flush=True,
    )
    start = perf_counter()
    expected = ref.predict(model)
    proof = topology_certificate(model)
    if record_digest(proof) != parent['topology_sha256']:
        raise ValueError('Changed physical partition')
    solver = CellSections(model, proof)
    counts = check_witness_partitions(graph, solver.checker)
    # Match every independent endpoint to its original physical mouth.
    anchors = {
        f'{k}/{o}': point(list(map(F, r['path_nm'][-1])))
        for k, items in expected.items()
        for o, r in items.items()
    }
    locs = solver.checker.query_anchors(anchors=anchors, pairs=[])['locations']
    for key, loc in locs.items():
        if owner['checked_ids'][loc['boundary_patch_id']] != labels[key.split('/')[-1]]:
            raise ValueError('Wrong approach endpoint')
    print(
        'geometric reference and full certificate',
        round(perf_counter() - start, 5),
        flush=True,
    )
    start = perf_counter()
    for stations, record in zip(planes.values(), records, strict=True):
        _assess(solver, stations, record, expected, owner, labels)
    print(
        'verified slabs',
        sum(len(r['checked']) for r in records),
        round(perf_counter() - start, 5),
        flush=True,
    )
    return dict(
        schema='topomt.benchlab.u-departure/1',
        model_sha256=model.digest,
        topology_sha256=parent['topology_sha256'],
        protocol_sha256=ref.PROTOCOL,
        parent_sha256=ref.PARENT,
        owner=owner,
        labels=labels,
        counts=counts,
        planes=records,
        reference=expected,
        scientific_attribution=dict(python=other.attribution, rust=data.attribution),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    _write(args.output, survey())
