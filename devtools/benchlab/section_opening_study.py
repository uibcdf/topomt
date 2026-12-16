"""Screen route sections against the complete support of physical openings."""

import argparse
import json
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from statistics import median
from time import perf_counter

from devtools.benchlab import atomic_junction_reference as grid
from devtools.benchlab import route_escape_study as prior
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.route_escape import _dot
from devtools.benchlab.section_openings import Sections, paths
from devtools.reference_validator.model import Model, point, record_digest
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt._ackredit import attributed

ROOT = prior.ROOT / 'devguide'
FOLDER = ROOT / 'evidence/dfnd_section_openings_v1'
PLAN = ROOT / 'DFND/section_openings_protocol.md'
PROTOCOL = 'ccd4377517abd7e0b93696f8a2ca47fc255abb5cc90df35b2b8b5e8f25771e51'
FORK = '22bad8e39887ea92e38d00a9bbbd0abd804f73196bb455c1267653cd69a1b3ae'
CASES = (*prior.CASES, 'offset_fork')
METHODS = ('original', 'carriers', 'patches', 'target')
DIGESTS = {
    'four_arm_crossing': '455e7686b450d1f7bace17dd4e62cbaf8b8e8c03fc14180ccd1e1ab8d4c2ebe5',
    'paired_channel_junctions': '3e6c32335a522efd17b45d5168754ce72bc2849db5b8ec4de84089b5514e980f',
    'branched_tube_y': 'a78968720d500b3e3dcb72b93918c13a4203462a49abdb85ec1c85b25a38e3d5',
    'curved_tube_120': '3b957c06c238c2c458dbfba42c13fda68d72846aa4522b7af01f1477ddeef75a',
}


def offset_fork() -> tuple[Model, dict, list[dict]]:
    """Build two named exits in the same plane with a wall between them."""
    raw = (FOLDER / 'offset_fork.json').read_bytes()
    if sha256(raw).hexdigest() != FORK:
        raise ValueError('Different offset fork')
    cfg = json.loads(raw)
    holes = grid.vacant_sites(cfg['vacant_segments'])
    model = grid.lattice_model(cfg, holes, FORK)
    step = F(cfg['spacing_nm'])
    grid.vacancy_corridors(model, holes, step)
    tips = {
        name: point([step * x for x in v]) for name, v in cfg['mouth_centers'].items()
    }
    positions = [(-step, F()), (F(), F())]
    for d in (
        '-0.04',
        '-0.032',
        '-0.03125',
        '-0.02',
        '0',
        '0.02',
        '0.03125',
        '0.032',
        '0.04',
    ):
        positions.extend((step + F(d), z) for z in (F(), F('0.02')))
    trials = [
        dict(p=point([x, 0, z]), n=(1, 0, 0), pair=('west', 'east'))
        for x, z in positions
    ]
    return model, tips, trials


def _locate(data, q):
    return prior._opening(data.dfn.region_graph, prior.locate(data, q))


@dataclass
class _Scan:
    candidates: list[set[int]]
    targets: list[dict[int, tuple]]
    paths: list[list[tuple]]
    owners: dict[tuple, int]


def _scan(method, model, data, ids, trials):
    begin = perf_counter()
    screen = (
        None if method == 'original' else Sections(model, data.dfn.region_graph, ids)
    )
    openings = []
    targets = []
    results = []
    for t in trials:
        p, n = t['p'], t['n']
        points = {}
        if screen is None:
            candidates = ids
        elif method == 'carriers':
            candidates = screen.carriers(p, n)
        else:
            points = screen.points(p, n)
            candidates = set(points)
        openings.append(candidates)
        targets.append(points)
        results.append(
            paths(model, p, n, points if method == 'target' else None)
            if candidates
            else []
        )
    search = perf_counter()
    owners = {
        q: _locate(data, q)
        for q in dict.fromkeys(h[-1] for row in results for h in row)
    }
    end = perf_counter()
    return _Scan(openings, targets, results, owners), (
        search - begin,
        end - search,
        end - begin,
    )


def _compare(model, data, ids, trials, repeats):
    scans: dict[str, _Scan] = {}
    times: dict[str, list[tuple[float, float, float]]] = {k: [] for k in METHODS}
    for i in range(repeats):
        start = i % len(METHODS)
        for method in METHODS[start:] + METHODS[:start]:
            value, cost = _scan(method, model, data, ids, trials)
            if scans.setdefault(method, value) != value:
                raise ValueError('Different results on repeat')
            times[method].append(cost)
    for key, measurements in times.items():
        print(
            key,
            'search, location, total (ms)',
            [round(1000 * median(c), 3) for c in zip(*measurements, strict=True)],
            flush=True,
        )
    return scans


def _reference(name, model, trials, solver, physical):
    if name == prior.BEND:
        folder = ROOT / 'evidence'
        main = _read(folder / 'dfnd_bend_sections_v1.json.gz', prior.MAIN)
        ends = _read(folder / 'dfnd_bend_terminals_v1.json.gz', prior.ENDS)
        for row, t in zip(
            main['cuts'] + ends['ends']['end']['cuts'], trials, strict=True
        ):
            if (
                prior._decode(row['position_nm']) != t['p']
                or tuple(row['normal']) != t['n']
            ):
                raise ValueError('Unmatched bend plane')
            yield set(row['channel_openings']), set(row['reachable'])
        return
    planes = {}
    for t in trials:
        p, n = t['p'], t['n']
        key = (n, _dot(n, p))
        if key not in planes:
            planes[key] = solver.cut(p, n)
        cut = planes[key]
        reached = cut.parts[cut.locate(p)]
        present = {physical[o] for r in cut.parts for o in r['openings']}
        yield present, {physical[o] for o in reached['openings']}


def _row(i, t, scans, refs, terminals):
    present, reachable = refs
    coarse = scans['carriers'].candidates[i]
    exact, points = scans['patches'].candidates[i], scans['patches'].targets[i]
    if not reachable <= present == exact <= coarse:
        raise ValueError(f'Different physical support at {i}')
    raw = scans['original'].paths[i]
    if raw != scans['carriers'].paths[i] or raw != scans['patches'].paths[i]:
        raise ValueError('Filtering changed a successful path')
    visits = []
    for method in ('original', 'target'):
        for kind, *path in scans[method].paths[i]:
            oid = scans[method].owners[path[-1]]
            if oid not in reachable or not all(
                _dot(t['n'], q) == _dot(t['n'], t['p']) for q in path
            ):
                raise ValueError('Path does not belong to the connected section')
            visits.append(
                dict(kind=kind, opening=oid, path_nm=[list(map(str, q)) for q in path])
            )
    return dict(
        position_nm=list(map(str, t['p'])),
        normal=list(t['n']),
        terminals=terminals,
        carriers=sorted(coarse),
        present=sorted(present),
        reachable=sorted(reachable),
        points=[dict(opening=k, point_nm=list(map(str, v))) for k, v in points.items()],
        visits=visits,
    )


@attributed('geometry', route='benchlab', retain=False)
def survey(name: str, certificate: Path | None = None, *, repeats: int = 1) -> dict:
    """Compare additional work on the same strict result with independent sections."""
    if (
        name not in CASES
        or repeats < 1
        or sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Different protocol or case, or invalid repeat count')
    model, tips, trials = offset_fork() if name == 'offset_fork' else prior.inputs(name)
    data, public = prior._receive(name, model, 'python')
    graph = data.dfn.region_graph
    mouths = {k: _locate(data, q) for k, q in tips.items()}
    ids = set(mouths.values())
    if len(ids) != len(tips) or ids != {o['id'] for o in public['openings']}:
        raise ValueError('Incomplete terminal inventory')
    if name != prior.BEND:
        for t, pair in zip(trials, prior._routes(model, tips, trials), strict=True):
            if [_locate(data, x) for x in pair] != [mouths[k] for k in t['pair']]:
                raise ValueError('Axial path changed its terminals')
    previous = None
    if name in DIGESTS:
        previous = _read(
            ROOT / f'evidence/dfnd_route_escape_v1/{name}.json.gz', DIGESTS[name]
        )
        if (
            previous['model_sha256'] != model.digest
            or previous['public'] != public
            or previous['openings'] != mouths
        ):
            raise ValueError('Changed reference case')
    scans = _compare(model, data, ids, trials, repeats)
    if certificate is None:
        proof = prior.topology_certificate(model)
    else:
        raw = certificate.read_bytes()
        if sha256(raw).hexdigest() != prior.SOURCES[name]:
            raise ValueError('Different topology certificate')
        proof = json.loads(raw)
    solver = prior.CellSections(model, proof)
    counts = prior.check_witness_partitions(graph, solver.checker)
    owners = {q: mouths[k] for k, q in tips.items()}
    physical = {oid: owners[q] for q, oid in prior._checked(solver, tips.values())}
    if len(physical) != len(mouths):
        raise ValueError('Terminals share a physical opening')
    rows = []
    segments: set[tuple[tuple, tuple]] = set()
    refs = _reference(name, model, trials, solver, physical)
    for i, (t, pair) in enumerate(zip(trials, refs, strict=True)):
        row = _row(i, t, scans, pair, [mouths[k] for k in t['pair']])
        rows.append(row)
        for oid, q in scans['patches'].targets[i].items():
            if owners.setdefault(q, oid) != oid:
                raise ValueError('Conflicting ownership of free intersection')
            if segment_is_free(model, t['p'], q) != (
                q in {path[-1] for path in scans['target'].paths[i]}
            ):
                raise ValueError('Different straight segment result')
        for m in ('original', 'target'):
            for _, *path in scans[m].paths[i]:
                segments.update(pairwise([t['p'], *path]))
                oid = scans[m].owners[path[-1]]
                if owners.setdefault(path[-1], oid) != oid:
                    raise ValueError('Conflicting crossing ownership')
    if any(not segment_is_free(model, a, b) for a, b in segments):
        raise ValueError('Path contacts an obstacle')
    if any(physical[k] != owners[q] for q, k in prior._checked(solver, owners)):
        raise ValueError('Different physical opening')
    if previous:
        if (
            previous['topology_sha256'] != record_digest(proof)
            or previous['physical'] != physical
        ):
            raise ValueError('Different reference partition')
        for before, after in zip(previous['rows'], rows, strict=True):
            if any(
                before[k] != after[k]
                for k in ('position_nm', 'normal', 'terminals', 'reachable')
            ):
                raise ValueError('Different reference section')
    return dict(
        schema='topomt.benchlab.section-openings/1',
        case=name,
        protocol_sha256=PROTOCOL,
        source_sha256=DIGESTS.get(name, FORK),
        model_sha256=model.digest,
        topology_sha256=record_digest(proof),
        counts=counts,
        public=public,
        physical=physical,
        openings=mouths,
        rows=rows,
        scientific_attribution=data.attribution,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--certificate', type=Path)
    parser.add_argument('--repeats', type=int, default=1)
    args = parser.parse_args()
    if args.output.exists() or (args.certificate and args.case not in prior.SOURCES):
        parser.error('Use a new destination and a registered certificate')
    _write(args.output, survey(args.case, args.certificate, repeats=args.repeats))
