"""Replay a terminal-length intervention on the Y and the unbranched control."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

from devtools.benchlab.graph_arms import detour_bands
from devtools.benchlab.junction_graph import _distances
from devtools.benchlab.junction_profile_study import WALK, WALK_SHA, log_volume_ratio
from devtools.benchlab.junction_walk import analyze_network
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings
from devtools.reference_validator.verify._interval import _exact, _Interval

FOLDER = CASE / 'graph_arms_v1'
VOLUMES = CASE / 'junction_profiles_v1/profiles.json'
VOLUME_SHA = '7801014a1bc1f1c7222e897942eb48e5788f5d8b49641635b2d493e5998950b0'


def _source(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f'Unexpected input digest for {path.name}')
    return json.loads(data)


def _graph(edges, exits):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    mouths = defaultdict(set)
    for v, m in exits:
        adj.setdefault(v, set())
        mouths[m].add(v)
    return dict(adj), dict(mouths)


def _extend(edges, exits, chosen, steps):
    new_edges = list(edges)
    new_exits = []
    adj, _ = _graph(edges, exits)
    new_id = max(adj) + 1
    for v, m in exits:
        if m == chosen:
            for _ in range(steps):
                new_edges.append((v, new_id))
                v = new_id
                new_id += 1
        new_exits.append((v, m))
    return new_edges, new_exits


def _eliminated(edges, exits, ids, mouths, chosen, steps):
    # Kirchhoff's equation on the original regions only. A chain of k+1
    # identical resistances has conductance 1/(k+1).
    idx = {v: i for i, v in enumerate(ids)}
    lap = np.zeros((len(ids), len(ids)))
    rhs = np.zeros((len(ids), len(mouths)))
    for a, b in edges:
        i, j = idx[a], idx[b]
        lap[i, i] += 1
        lap[j, j] += 1
        lap[i, j] -= 1
        lap[j, i] -= 1
    for v, m in exits:
        conductance = 1 / (steps + 1) if m == chosen else 1
        lap[idx[v], idx[v]] += conductance
        rhs[idx[v], mouths.index(m)] += conductance
    return np.linalg.solve(lap, rhs)


def _experiment(edges, exits, chosen, steps):
    base, original_mouths = _graph(edges, exits)
    augmented, sinks = _extend(edges, exits, chosen, steps)
    full, mouths = _graph(augmented, sinks)
    d = {m: _distances(full, s) for m, s in mouths.items()}
    walk = analyze_network(augmented, sinks)
    fine, originals = walk['fine'], sorted(base)
    positions = {v: i for i, v in enumerate(fine['ids'])}
    q = np.array([fine['q'][positions[v]] for v in originals])
    effective = _eliminated(edges, exits, originals, walk['openings'], chosen, steps)
    error = float(np.max(np.abs(q - effective)))
    if error > 1e-10:
        raise ValueError('Explicit and eliminated terminal chains disagree')
    fields = {
        v: dict(hops=[d[m][v] for m in walk['openings']], first_exit=row.tolist())
        for v, row in zip(originals, q, strict=True)
    }
    bands = detour_bands(full, mouths, original=base, original_mouths=original_mouths)
    return fields, bands, error


def _study(original, saved):
    graph = original['graph']
    (comp,) = [c for c in graph['components'] if len(c['opening_ids']) >= 2]
    frozen = saved['components'][str(comp['component_id'])]
    anchors = frozen['evaluation']
    names = anchors['opening_names']
    target = names['east'] if 'east' in names else names['entry']
    order = frozen['openings']
    column = order.index(target)
    edges, exits = _crossings(graph, comp)
    runs = {}
    first, base_fields, previous = {}, {}, {}
    for k in (0, 3, 6):
        fields, bands, error = _experiment(edges, exits, target, k)
        if not k:
            first, base_fields = bands, fields
            for i, v in enumerate(frozen['fine']['ids']):
                expected = [comp['per_opening'][str(m)]['depth'][str(v)] for m in order]
                if expected != fields[v]['hops'] or not np.allclose(
                    frozen['fine']['q'][i], fields[v]['first_exit'], rtol=0, atol=1e-10
                ):
                    raise ValueError(
                        'Original distances or probabilities differ from the saved walk'
                    )
        else:
            if bands != first:
                raise ValueError(
                    'Pairwise excess or a separating band changed under terminal extension'
                )
            for v, row in fields.items():
                expected = [
                    d + (k if j == column else 0)
                    for j, d in enumerate(base_fields[v]['hops'])
                ]
                if (
                    row['hops'] != expected
                    or row['first_exit'][column]
                    > previous[v]['first_exit'][column] + 1e-10
                ):
                    raise ValueError(
                        'Original-state distances or exit monotonicity failed'
                    )
        previous = fields
        runs[k] = dict(regions=fields, max_elimination_error=error)
    evaluation = []
    for item in first['separators']:
        arms = {m: item['residual'][i] for m, i in item['mouth_to_residual'].items()}
        evaluation.append(
            dict(
                contains_origin=set(anchors['reference_region_ids']).issubset(
                    item['regions']
                ),
                distal_in_own_arm={
                    name: set(a['region_ids']).issubset(arms[a['opening']])
                    for name, a in anchors['distal_arms'].items()
                },
            )
        )
    return dict(
        model_sha256=original['model_sha256'],
        component_id=comp['component_id'],
        probe_A=original['probe_A'],
        input_attribution=saved['input_attribution'],
        mouth_order=order,
        mouth_names=names,
        extended_mouth=target,
        bands=first,
        runs=runs,
        evaluation=evaluation,
        reference_regions=anchors['reference_region_ids'],
    )


def _energy(bands, volumes):
    weights = defaultdict(list)
    for row in volumes['regions']:
        weights[bands['worst_detour'][row['id']]].append(
            _Interval(*map(Fraction, row['volume_A3']))
        )
    layers = {k: sum(vs, _exact(0)) for k, vs in weights.items()}
    total = sum(layers.values(), _exact(0))
    if [str(total.lower), str(total.upper)] != volumes['summed_region_volume_A3']:
        raise ValueError('Detour layers lost original free volume')
    ref = min(layers)
    return {
        k: dict(
            count=len(weights[k]),
            volume_A3=[str(v.lower), str(v.upper)],
            delta_F_kBT=log_volume_ratio(layers[ref], v) if k != ref else ['0', '0'],
        )
        for k, v in sorted(layers.items())
    }


def replay() -> dict:
    """Reproduce both tunnel measurements from the frozen graph and volume files."""
    raw, walks = _source(SOURCE, SOURCE_SHA), _source(WALK, WALK_SHA)
    volumes = _source(VOLUMES, VOLUME_SHA)
    cases = {
        case: _study(data, walks['cases'][case]) for case, data in raw['cases'].items()
    }
    y = cases['branched_tube_y']
    if y['model_sha256'] != volumes['model_sha256']:
        raise ValueError('Mismatched Y configurational volume model')
    y['energy_by_original_detour'] = _energy(y['bands'], volumes)
    return dict(
        schema='topomt.benchlab.graph-arm-extension/1',
        graph_sha256=SOURCE_SHA,
        walk_sha256=WALK_SHA,
        volume_sha256=VOLUME_SHA,
        protocol_sha256=sha256((FOLDER / 'protocol.md').read_bytes()).hexdigest(),
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(replay(), sort_keys=True, allow_nan=False, indent=1) + '\n'
    )
