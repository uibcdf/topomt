"""Compare finite ray exits with the connected sections of four strict DFNs."""

import argparse
import json
from collections.abc import Iterable
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from time import perf_counter

from devtools.benchlab import bend_section_study as bend
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.atomic_junction_reference import DIGESTS, atomic_fixture
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.bend_terminal_study import MAIN
from devtools.benchlab.catalog_topology import _check_public, run
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_reference import BEND, ROOT, Y, input_profile
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.route_escape import candidates
from devtools.benchlab.shape_study import locate
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.model import Model, decode_point, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result

PLAN = ROOT / 'devguide/DFND/route_escape_protocol.md'
PROTOCOL = 'cbb3e48fc762b837ab531b90f736360c420ff1b139fe0e79f48fc073654767ec'
ENDS = 'b6d86347ed79428787778704de550d5ba520c768be2412c66c7d7d625fbe150b'
SOURCES = {
    BEND: '8dcf33ab2bd4df87b6350240388b745751488dc76ce7a88619245a99bd12a9c1',
    Y: '481f43262ca76eb2c5d0dbd9c1df4583365157ae07737acaa863563953c29ddf',
}
CASES = (BEND, Y, *DIGESTS)


def _decode(p):
    return point(list(map(F, p)))


def inputs(name: str) -> tuple[Model, dict, list[dict]]:
    """Bind all route stations to their physical terminal pair."""
    trials = []
    if name == BEND:
        model, route, _ = bend.inputs()
        base = ROOT / 'devguide/evidence'
        first = _read(base / 'dfnd_bend_sections_v1.json.gz', MAIN)
        extra = _read(base / 'dfnd_bend_terminals_v1.json.gz', ENDS)
        if any(
            r['model_sha256'] != model.digest or r['result_key'] != route['key']
            for r in (first, extra)
        ):
            raise ValueError('Different bend route')
        path = bend.center._path(route['metrics'])
        tips = {'start': path[0], 'end': path[-1]}
        for row in first['cuts'] + extra['ends']['end']['cuts']:
            trials.append(
                dict(
                    p=_decode(row['position_nm']),
                    n=tuple(row['normal']),
                    pair=('start', 'end'),
                    saved=row['reachable'],
                    fraction=row['fraction'],
                    half_span=row['half_span'],
                )
            )
        return model, tips, trials

    if name == Y:
        model, profile = input_profile(Y)
        tips = {
            k: decode_point(a['point'])
            for k, a in profile['anchors'].items()
            if k != 'junction'
        }
        for x in (-6, -3, -1, 0, 1, 3, 6):
            trials.append(
                dict(p=point([F(x, 10), 0, 0]), n=(1, 0, 0), pair=('west', 'east'))
            )
        trials.append(dict(p=point([0, 0, 0]), n=(1, 1, 0), pair=('west', 'north')))
    else:
        model, cfg, _ = atomic_fixture(name)
        step = F(cfg['spacing_nm'])
        tips = {
            k: point([step * x for x in a]) for k, a in cfg['mouth_centers'].items()
        }
        for center, _, _ in cfg['junction_centers']:
            for offset in (-40, -32, -20, 0, 20, 32, 40):
                for height in (0, F(1, 50)):
                    p = point([center * step + F(offset, 1000), 0, height])
                    trials.append(
                        dict(p=p, n=(1, 0, 0), pair=('west', 'east'), offset=offset)
                    )
        if name == 'four_arm_crossing':
            trials.append(
                dict(p=point([0, 0, 0]), n=(0, 1, 0), pair=('south', 'north'))
            )
    return model, tips, trials


def _routes(model, tips, trials):
    for t in trials:
        a, b = (tips[k] for k in t['pair'])
        if t['p'][2]:
            a, b = ((*q[:2], t['p'][2]) for q in (a, b))
        if not all(segment_is_free(model, p, q) for p, q in pairwise((a, t['p'], b))):
            raise ValueError('Station lost its terminal path')
        yield a, b


def assign(row: dict, owners: dict, terminals: list[int]) -> dict:
    """Use actual hull points to label each success relative to a selected path."""
    frame = set()
    projected = set()
    for ray in row['rays']:
        if ray['exit_nm'] is None:
            continue
        oid = owners.get(_decode(ray['exit_nm']))
        if oid is None:
            raise ValueError('Unassigned exit')
        ray['opening'] = oid
        if ray['frame']:
            frame.add(oid)
        if ray['patches']:
            projected.add(oid)
    found = frame | projected
    return dict(
        frame=sorted(frame),
        projected=sorted(projected),
        terminal=sorted(found.intersection(terminals)),
        side=sorted(found.difference(terminals)),
    )


def _receive(name, model, backend):
    # The saved widest bend is bound to the original catalog PDB query.
    if name == BEND:
        topo = run(name, 1.4, backend=backend)
    else:
        network, raw = native_result(model, backend=backend)
        topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    _check_public(topo, graph)
    (parent,) = [f for f in topo.values() if f.feature_type == 'channel']
    depth = topo.get_feature_depth_profile(parent.feature_id)
    openings = [
        dict(id=k, mouth=o['mouth_id'], patches=o['patch_ids'])
        for k, o in depth['openings'].items()
    ]
    return data, dict(
        parent=parent.feature_id,
        component_key=depth['component_key'],
        result_key=depth['result_key'],
        openings=openings,
    )


def _checked(solver, points: Iterable[tuple]):
    ends = list(dict.fromkeys(points))
    for i in range(0, len(ends), 32):
        queries = {str(k): q for k, q in enumerate(ends[i : i + 32])}
        locations = solver.checker.query_anchors(anchors=queries, pairs=[])['locations']
        for k, q in queries.items():
            loc = locations[k]
            if loc['point_state'] != 'free' or not loc['boundary_patch_id']:
                raise ValueError('Crossing lacks a checked physical opening')
            yield q, loc['boundary_patch_id']


def _verify_segment(model, row):
    p = _decode(row['position_nm'])
    for r in row['rays']:
        d = point(r['direction'])
        q = along(p, d, hull_distance(model, p, d))
        free = segment_is_free(model, p, q)
        if (list(map(str, q)) if free else None) != r['exit_nm']:
            raise ValueError('Different segment result or crossing')
        if free:
            yield q


def _verify(name, model, certificate, graph, owners, mouths, trials, rows):
    if certificate is None:
        proof = topology_certificate(model)
    else:
        blob = certificate.read_bytes()
        if sha256(blob).hexdigest() != SOURCES[name]:
            raise ValueError('Different shared proof')
        proof = json.loads(blob)
    solver = CellSections(model, proof)
    counts = check_witness_partitions(graph, solver.checker)
    mapping: dict[str, int] = {}
    for p, physical in _checked(solver, owners):
        if mapping.setdefault(physical, owners[p]) != owners[p]:
            raise ValueError('Different physical opening')
    if len(mapping) != len(mouths) or set(mapping.values()) != set(mouths.values()):
        raise ValueError('Incomplete opening map')
    cuts = {}
    for t, row in zip(trials, rows, strict=True):
        if name == BEND:
            reachable = t['saved']
        else:
            n, p = t['n'], t['p']
            key = (n, sum(x * y for x, y in zip(n, p, strict=True)))
            if key not in cuts:
                cuts[key] = solver.cut(p, n)
            cut = cuts[key]
            part = cut.parts[cut.locate(p)]
            reachable = sorted(mapping[pid] for pid in part['openings'])
        if not set(row['terminal'] + row['side']) <= set(reachable):
            raise ValueError('A positive ray disagrees with the connected section')
        row['reachable'] = reachable
    return dict(topology_sha256=record_digest(proof), physical=mapping, counts=counts)


@attributed('geometry', route='benchlab', retain=False)
def survey(name: str, certificate: Path | None = None) -> dict:
    """Check ray ownership and retain every success and missed section exit."""
    if name not in CASES or sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed study protocol or case')
    model, tips, trials = inputs(name)
    start = perf_counter()
    data, public = _receive(name, model, 'rust')
    other, second = _receive(name, model, 'python')
    graph = data.dfn.region_graph
    if public != second or graph != other.dfn.region_graph:
        raise ValueError('Different strict results')
    if name == BEND:
        prior = _read(ROOT / 'devguide/evidence/dfnd_bend_sections_v1.json.gz', MAIN)
        if public['result_key'] != prior['result_key']:
            raise ValueError('Changed bend result')
    print('dual DFND', round(perf_counter() - start, 5), flush=True)
    start = perf_counter()
    witnesses = {
        pid: _decode(graph['patches'][pid]['witness_nm'])
        for o in public['openings']
        for pid in o['patches']
    }
    rows = [candidates(model, t['p'], t['n'], witnesses) for t in trials]
    print(
        'directions and finite rays',
        len(rows),
        round(perf_counter() - start, 5),
        flush=True,
    )
    ends = (
        list(_routes(model, tips, trials))
        if name != BEND
        else [(tips['start'], tips['end'])] * len(trials)
    )
    start = perf_counter()
    owners = {}
    positions = [
        *tips.values(),
        *(p for pair in ends for p in pair),
        *(
            _decode(r['exit_nm'])
            for row in rows
            for r in row['rays']
            if r['exit_nm'] is not None
        ),
    ]
    for q in dict.fromkeys(positions):
        owners[q] = _opening(graph, locate(data, q))
    mouths = {k: owners[p] for k, p in tips.items()}
    if len(set(mouths.values())) != len(mouths) or set(mouths.values()) != {
        o['id'] for o in public['openings']
    }:
        raise ValueError('Terminal inventory changed')
    for row, t, pair in zip(rows, trials, ends, strict=True):
        terminals = [mouths[k] for k in t['pair']]
        if [owners[p] for p in pair] != terminals:
            raise ValueError('Parallel route changed terminals')
        row['terminals'] = terminals
        row.update(assign(row, owners, terminals))
        if name == BEND:
            row.update(fraction=t['fraction'], half_span=t['half_span'])
    print(
        'DFN crossing lookup', len(owners), round(perf_counter() - start, 5), flush=True
    )
    start = perf_counter()
    hits = sum(1 for row in rows for _ in _verify_segment(model, row))
    print('verified segments, hits', hits, round(perf_counter() - start, 5), flush=True)
    start = perf_counter()
    verified = _verify(name, model, certificate, graph, owners, mouths, trials, rows)
    print(
        'reference topology and sections', round(perf_counter() - start, 5), flush=True
    )
    return dict(
        schema='topomt.benchlab.route-escape/1',
        case=name,
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        public=public,
        openings=mouths,
        rows=rows,
        scientific_attribution=dict(python=other.attribution, rust=data.attribution),
        **verified,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args()
    if args.output.exists() or (args.certificate and args.case not in SOURCES):
        parser.error('Use a fresh destination and a registered certificate')
    _write(args.output, survey(args.case, args.certificate))
