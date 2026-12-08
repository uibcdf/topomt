"""Repeat the trap-free Y walk from each mouth and compare region identities."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_walk_study import SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.outward_walk import route_costs
from devtools.benchlab.pruned_outward_walk import compare_pruning
from devtools.benchlab.pruned_route_frontier import (
    FOLDER,
    _attach_patch_ids,
    _cut,
    route_frontier,
)

EAST_SHA = '998d662800ac3599041dd6a7fe35847321dabd0cf9aac1a33beb136cfbd1674e'


def compare_entries(
    edges: list[tuple[int, int]],
    exits: list[tuple[int, int]],
    *,
    count: int,
    seed_base: int,
) -> tuple[dict, dict]:
    """Reorient and prune independently, comparing the resulting exact supports."""
    full, mouths = _graph(edges, exits)
    if len(mouths) != 3:
        raise ValueError('The three-entry control requires exactly three mouths')
    runs: dict[int, dict] = {}
    for source in sorted(mouths):
        seed = seed_base + source
        pruned = compare_pruning(edges, exits, source, count=0, seed=seed)
        kept = pruned['exit_reachable_control'] or pruned['with_exit_patches']
        live = set(kept['surviving_regions'])
        depth = {v: pruned['depth'][v] for v in sorted(live)}
        result = route_frontier(edges, exits, source, depth, count=count, seed=seed)
        for dest, exclusive in result['exclusive'].items():
            costs, _ = route_costs(full, pruned['depth'], mouths[dest])
            if {v for v, cost in costs.items() if cost[0] == 0} != set(
                result['shared']
            ).union(exclusive):
                raise ValueError(
                    'Directed reachability and minimum-retreat routes disagree'
                )
        runs[source] = dict(
            result, depth=depth, surviving_patch_counts=kept['surviving_patch_counts']
        )

    retained_by_all = set.intersection(*(set(r['depth']) for r in runs.values()))
    arms = {
        m: sorted(
            set(runs[m]['shared']).intersection(
                *(r['exclusive'][m] for s, r in runs.items() if s != m)
            )
        )
        for m in runs
    }
    direct_choice = set.intersection(
        *(set(r['endpoints_for_both']) for r in runs.values())
    )
    return dict(
        common_boundary=sorted(
            set.intersection(*(set(r['common_endpoints']) for r in runs.values()))
        ),
        direct_choice_for_all=sorted(direct_choice),
        consensus_cut=_cut(full, retained_by_all, mouths, direct_choice),
        agreed_arms=arms,
        unassigned_survivors=sorted(retained_by_all.difference(*arms.values())),
        missing_in_some_entries=sorted(full.keys() - retained_by_all),
    ), runs


def replay() -> dict:
    """Bind the comparison to the original Y graph and the measured eastern result."""
    east = _source(FOLDER / 'results.json', EAST_SHA)
    original = _source(SOURCE, SOURCE_SHA)['cases'][east['case']]
    graph = original['graph']
    comp = next(
        c for c in graph['components'] if c['component_id'] == east['component_id']
    )
    edges, exits = _crossings(graph, comp)
    first = east['source']
    batch = east['batch']
    comparison, runs = compare_entries(
        edges, exits, count=batch['injected'], seed_base=batch['seed'] - first
    )
    for m, run in runs.items():
        _attach_patch_ids(run, graph)
        native = comp['per_opening'][str(m)]['depth']
        if any(native[str(v)] != d for v, d in run['depth'].items()):
            raise ValueError('The entry distances differ from the saved DFN')
    for key, value in runs[first].items():
        if (
            key != 'surviving_patch_counts'
            and json.loads(json.dumps(value)) != east[key]
        ):
            raise ValueError(f'The repeated eastern result changed at {key}')
    return dict(
        schema='topomt.benchlab.three-entry-frontiers/1',
        east_sha256=EAST_SHA,
        graph_sha256=SOURCE_SHA,
        protocol_sha256=sha256((FOLDER / 'other_entries.md').read_bytes()).hexdigest(),
        case=east['case'],
        probe_A=east['probe_A'],
        model_sha256=east['model_sha256'],
        component_id=east['component_id'],
        mouth_names=east['mouth_names'],
        input_attribution=east['input_attribution'],
        landmarks=east['landmarks'],
        entries=runs,
        comparison=comparison,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(), sort_keys=True, indent=1) + '\n')
