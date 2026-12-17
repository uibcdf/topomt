"""Compare graph separators, full spatial support and transverse cuts on the Y."""

import argparse
import json
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from devtools.benchlab import y_cut_extent as geometry
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.catalog_topology import run
from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_arms_study import VOLUME_SHA, VOLUMES, _graph, _source
from devtools.benchlab.junction_graph import _band, _cut, _partition
from devtools.benchlab.junction_reference import (
    BANDS,
    BEND,
    PROTOCOL_SHA,
    Y,
    input_profile,
)
from devtools.benchlab.junction_study import _evaluate, observe
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.probe_access_volumes import _check_model, _sum
from devtools.benchlab.route_escape_study import SOURCES
from devtools.benchlab.shape_study import locate
from devtools.benchlab.slab_exits import SlabExits
from devtools.reference_validator.model import Box, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify._interval import _exact, _Interval, _outward
from devtools.reference_validator.verify.geometry import contains
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _incidence

PLAN = '8375285f0738a5be6e2f78da026801fbd8743187b8215b6bcc4687815f1725f2'
CUTS = '5f037899fa9a9091df509dbdfeccbc0805608c68d30f2e745d5b4e0f3610e6ce'
SPACINGS = {'1': F(1, 10), '0.5': F(1, 20)}


def frozen() -> tuple[dict, dict, dict]:
    """Reconstruct both thinning orders and bind all regional volumes to their graph."""
    saved = _source(SOURCE, SOURCE_SHA)
    row = saved['cases'][Y]
    graph = row['graph']
    old = _source(CASE / 'fugitive_walk_v1/extent.json', CUTS)
    profile = _source(VOLUMES, VOLUME_SHA)
    (component,) = graph['components']
    adjacency, mouths = _graph(*_crossings(graph, component))
    measured = extent(adjacency, mouths)
    weights = {r['id']: _Interval(*map(F, r['volume_A3'])) for r in profile['regions']}
    if (
        saved['protocol_sha256'] != PROTOCOL_SHA
        or measured != old['inference']
        or old['graph_sha256'] != SOURCE_SHA
        or profile['source_sha256'] != SOURCE_SHA
        or row['model_sha256'] != profile['model_sha256']
        or weights.keys() != adjacency.keys()
        or _sum(weights.values())
        != _Interval(*map(F, profile['summed_region_volume_A3']))
    ):
        raise ValueError('Changed source graph, cut or regional volume assignment')
    return graph, weights, {'initial': measured['initial'], **measured['thinned']}


def _mean(positions, ids):
    return point(
        [
            sum(axis, F()) / len(ids)
            for axis in zip(*(positions[v] for v in ids), strict=True)
        ]
    )


def _volume(value):
    if value.upper - value.lower >= F(1, 10**6):
        raise ArithmeticError('Unresolved volume')
    return [str(value.lower), str(value.upper)]


def _decode(values):
    return point(list(map(F, values)))


def compare_nodes(left: set, right: set, weights: dict) -> dict:
    """Count each changed region once even if the two volumes nearly cancel."""

    def add(ids):
        return _volume(_sum(weights[i] for i in ids))

    return dict(
        common=sorted(left & right),
        common_A3=add(left & right),
        only_left_A3=add(left - right),
        only_right_A3=add(right - left),
        difference_A3=add(left ^ right),
    )


def _receive(model, graph):
    topo = run(Y, 2.4, backend='python')
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    native = data.dfn.region_graph
    cells = {c['tetrahedron_id']: c['atom_indices'] for c in native['cells']}
    regions = [
        {
            k: n[k]
            for k in ('id', 'component_id', 'witness_nm', 'patch_ids', 'tetrahedron_id')
        }
        | {'atom_indices': cells[n['tetrahedron_id']]}
        for n in native['nodes']
    ]
    for key, rows in [
        ('regions', regions),
        *((k, native[k]) for k in ('openings', 'patches', 'seams')),
    ]:
        if json.loads(json.dumps(rows)) != graph[key]:
            raise ValueError(f'Changed native {key}')
    (parent,) = [f for f in topo.values() if f.feature_type == 'channel']
    profile = topo.get_feature_depth_profile(parent.feature_id)
    public = dict(
        parent=parent.feature_id,
        component_key=profile['component_key'],
        result_key=profile['result_key'],
        mouths={k: v['mouth_id'] for k, v in profile['openings'].items()},
    )
    return data, public


def _ranges(bounds, ids):
    axes = []
    for i in range(3):
        lo, hi = zip(*(bounds[v][i] for v in ids), strict=True)
        axes.append(
            [
                [str(min(x.lower for x in lo)), str(min(x.upper for x in lo))],
                [str(max(x.lower for x in hi)), str(max(x.upper for x in hi))],
            ]
        )
    return axes


def _predict(cut, positions, bounds, weights, terminals, tips, sections, slab):
    (ids,) = cut['zones']
    center = _mean(positions, ids)
    arms = {r['mouths'][0]: set(r['regions']) for r in cut['residual'] if r['mouths']}
    residual = [
        dict(**r, volume_A3=_volume(_sum(weights[i] for i in r['regions'])))
        for r in cut['residual']
    ]
    row = dict(
        regions=ids,
        center_nm=list(map(str, center)),
        limits_nm=_ranges(bounds, ids),
        volume_A3=_volume(_sum(weights[i] for i in ids)),
        residual=residual,
        grids={},
    )
    axes = geometry.directions(center, terminals)
    boxes: dict[str, Box] = {}
    if axes is None:
        row['status'] = 'ambiguous_axes'
        return row, boxes
    for spacing, step in SPACINGS.items():
        gates = geometry.scan(center, step, axes, arms, bounds, tips, sections)
        box, report = geometry.reconstruction(slab, gates)
        row['grids'][spacing] = dict(gates=gates, **report)
        if box:
            boxes[spacing] = box
    return row, boxes


def _geometry(model, graph, weights, candidates, data, checker):
    def opening(p):
        return _opening(graph, locate(data, p))

    slab = SlabExits(model, opening)

    @cache
    def sections(n, h):
        return len(checker.cut(point([h * x for x in n]), n).parts)

    @cache
    def measure(box):
        return _outward(_exact(1000) * geometry.volume_nm3(slab, box), 80)

    full = measure(bounding_box(model))
    total = _sum(weights.values())
    if max(full.lower, total.lower) > min(full.upper, total.upper):
        raise ArithmeticError('Regional volumes differ from the whole hull')
    offsets = {a.source_id: i for i, a in enumerate(model.atoms)}
    bounds = {}
    for r in graph['regions']:
        ids = tuple(sorted(offsets[i] for i in r['atom_indices']))
        bounds[r['id']] = geometry.free_bounds(slab.atlas, ids)
    positions = {r['id']: _decode(r['witness_nm']) for r in graph['regions']}
    tips = {
        o['id']: [
            model.atoms[offsets[i]].center
            for j in o['patch_ids']
            for i in graph['patches'][j]['atom_indices']
        ]
        for o in graph['openings']
    }
    adj, edges, mouths = _incidence(
        data.dfn.region_graph, data.dfn.region_graph['components'][0]
    )
    terminals = {k: _mean(positions, v) for k, v in mouths.items()}
    rows = {}
    boxes = {}
    for key, cut in candidates.items():
        row, supports = _predict(
            cut, positions, bounds, weights, terminals, tips, sections, slab
        )
        rows[key] = row
        for grid, box in supports.items():
            boxes[key, grid] = box
            row['grids'][grid].update(
                volume_A3=_volume(measure(box)),
                box_nm=[list(map(str, p)) for p in (box.lower, box.upper)],
            )
    differences = [
        dict(
            left=a,
            right=b,
            **compare_nodes(set(rows[a]['regions']), set(rows[b]['regions']), weights),
        )
        for a, b in combinations(rows, 2)
    ]
    spatial = [
        dict(
            left=a,
            right=b,
            difference_A3=_volume(geometry.compare_boxes(boxes[a], boxes[b], measure)),
        )
        for a, b in combinations(boxes, 2)
    ]
    study = dict(
        cuts=rows,
        graph_differences=differences,
        box_differences=spatial,
        total_A3=_volume(full),
        planes=sections.cache_info().currsize,
    )
    return study, boxes, (positions, adj, edges, mouths)


def _landmarks(model, data, graph_state, row, boxes):
    positions, adj, edges, mouths = graph_state
    center = _decode(row['center_nm'])
    cuts = {
        r: _cut(adj, edges, mouths, positions, center, r)
        for pair in BANDS
        for r in pair
    }
    ids = row['regions']
    candidate = dict(
        component_id=data.dfn.region_graph['components'][0]['id'],
        center_nm=row['center_nm'],
        optimal_region_ids=ids,
        optimum_groups=_partition(adj, ids),
        opening_ids=sorted(mouths),
        bands=[_band(cuts[a], cuts[b]) for a, b in BANDS],
    )
    result = _evaluate(Y, data, [candidate], model, input_profile(Y)[1], 'python')
    origin = result['held_out']
    result['origin_in_cut'] = bool(set(ids) & set(origin['region_ids']))
    result['center_in_cut'] = bool(set(ids) & set(result['center']['region_ids']))
    result['bands'] = candidate['bands']
    arms = {p['mouths'][0]: set(p['regions']) for p in row['residual'] if p['mouths']}
    result['distal_in_own_graph_arm'] = {
        name: set(arm['distal']['region_ids'])
        <= arms[result['opening_witnesses'][name]['opening_id']]
        for name, arm in result['arms'].items()
    }
    for grid, box in boxes.items():
        row['grids'][grid].update(
            contains_origin=contains(box, _decode(origin['point_nm'])),
            contains_distal={
                k: contains(box, _decode(v['distal']['point_nm']))
                for k, v in result['arms'].items()
            },
        )
    return result


@attributed('dfnd', route='benchlab')
def study(certificate: Path | None = None) -> dict:
    """Measure both orders and the initial band before consulting the landmarks."""
    if sha256((CASE / 'cut_protocol.md').read_bytes()).hexdigest() != PLAN:
        raise ValueError('Changed cut protocol')
    graph, weights, candidates = frozen()
    model, _ = input_profile(Y)
    data, public = _receive(model, graph)
    proof = (
        topology_certificate(model)
        if certificate is None
        else _source(certificate, SOURCES[Y])
    )
    checker = CellSections(model, proof)
    counts = check_witness_partitions(data.dfn.region_graph, checker.checker)
    result, boxes, state = _geometry(model, graph, weights, candidates, data, checker)
    for key, row in result['cuts'].items():
        row['evaluation'] = _landmarks(
            model, data, state, row, {g: b for (k, g), b in boxes.items() if k == key}
        )
    original = _source(SOURCE, SOURCE_SHA)['cases']
    bend = observe(BEND, backend='python')
    if (
        json.loads(json.dumps(bend['graph'])) != original[BEND]['graph']
        or bend['evaluation'] != original[BEND]['evaluation']
    ):
        raise ValueError('Changed bent control')
    result.update(
        schema='topomt.benchlab.y-cut-extent/1',
        protocol_sha256=PLAN,
        model_sha256=model.digest,
        graph_sha256=SOURCE_SHA,
        volumes_sha256=VOLUME_SHA,
        cuts_sha256=CUTS,
        topology_sha256=record_digest(proof),
        witnesses=counts,
        public=public,
        bend=dict(
            public=bend['graph']['public'],
            criteria=bend['evaluation']['criteria'],
            arms=[
                [b['terminal_arms'] for b in c['bands']]
                for c in bend['graph']['components']
            ],
        ),
    )
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output path')
    _write(args.output, study(args.certificate))
