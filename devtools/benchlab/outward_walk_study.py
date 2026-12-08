"""Replay all directed entries on the frozen Y and its bent-channel control."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_profile_study import WALK, WALK_SHA
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.outward_walk import outward_walk, route_costs, sample_paths

FOLDER = CASE / 'outward_walk_v1'
PRIMARY_SHA = 'd43633b40732cf84b6efd65d324ef33f744b3b86b296aed44ba937caa93134a8'


def _from_all_mouths(edges, exits, mouths, first_touch):
    runs = {m: outward_walk(edges, exits, m, first_touch=first_touch) for m in mouths}
    fronts = [set(row['shared_front']) for row in runs.values()]
    return dict(
        entries=runs,
        front_union=sorted(set.union(*fronts)),
        front_intersection=sorted(set.intersection(*fronts)),
    )


def replay() -> dict:
    """Calculate the exact rational fields on the two previously recorded graphs."""
    raw, walk = _source(SOURCE, SOURCE_SHA), _source(WALK, WALK_SHA)
    cases = {}
    for name, original in raw['cases'].items():
        graph = original['graph']
        (comp,) = [c for c in graph['components'] if len(c['opening_ids']) >= 2]
        edges, exits = _crossings(graph, comp)
        saved = walk['cases'][name]
        anchors = saved['components'][str(comp['component_id'])]['evaluation']
        names = anchors['opening_names']
        cases[name] = dict(
            model_sha256=original['model_sha256'],
            probe_A=original['probe_A'],
            component_id=comp['component_id'],
            mouth_names=names,
            reference_regions=anchors['reference_region_ids'],
            distal_regions={
                k: v['region_ids'] for k, v in anchors['distal_arms'].items()
            },
            input_attribution=saved['input_attribution'],
            crossing=_from_all_mouths(edges, exits, sorted(names.values()), False),
            first_touch=_from_all_mouths(edges, exits, sorted(names.values()), True),
        )
    return dict(
        schema='topomt.benchlab.outward-walk/1',
        graph_sha256=SOURCE_SHA,
        walk_sha256=WALK_SHA,
        protocol_sha256=sha256((FOLDER / 'protocol.md').read_bytes()).hexdigest(),
        probability_encoding='rational',
        cases=cases,
    )


def _rational(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(f'Unexpected result type {type(value).__name__}')


def diagnose() -> dict:
    """Measure the smallest relaxations and sample 10,000 real trajectories per Y entry."""
    original = _source(SOURCE, SOURCE_SHA)
    primary = _source(FOLDER / 'results.json', PRIMARY_SHA)
    cases = {}
    for name, saved in primary['cases'].items():
        graph = original['cases'][name]['graph']
        comp = next(
            c for c in graph['components'] if c['component_id'] == saved['component_id']
        )
        edges, exits = _crossings(graph, comp)
        neighbors, mouths = _graph(edges, exits)
        entries = {}
        for s, row in saved['crossing']['entries'].items():
            depth = {int(v): r['depth'] for v, r in row['regions'].items()}
            possible: set[int] = set()
            paths: dict[int, dict] = {}
            for m, support in mouths.items():
                if m == int(s):
                    continue
                costs, successor = route_costs(neighbors, depth, support)
                possible.update(v for v, c in costs.items() if c[0] == 0)
                paths[m] = {}
                for v in saved['reference_regions']:
                    path = [v]
                    while path[-1] not in support:
                        path.append(successor[path[-1]])
                    paths[m][v] = dict(
                        inward_level_hops=list(costs[v]),
                        regions=path,
                        depths=[depth[i] for i in path],
                    )
            ids = sorted(int(v) for v in row['traps'] if int(v) in possible)
            entries[s] = dict(
                reference_to_mouth=paths,
                traps_with_level_route=ids,
                original_mass_at_those_traps=sum(
                    (Fraction(row['traps'][str(v)]) for v in ids), Fraction(0)
                ),
            )
            if name == 'branched_tube_y':
                entries[s]['sample'] = sample_paths(
                    edges, exits, int(s), count=10000, seed=20261208 + int(s)
                )
        cases[name] = dict(entries=entries)
    return dict(
        schema='topomt.benchlab.outward-walk-controls/1',
        primary_sha256=PRIMARY_SHA,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument(
        '--controls',
        action='store_true',
        help='Run the follow-up on the frozen primary result',
    )
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(
            diagnose() if args.controls else replay(),
            default=_rational,
            sort_keys=True,
            indent=1,
        )
        + '\n'
    )
