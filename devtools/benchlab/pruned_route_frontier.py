"""Locate transitions from two reachable exits to one on the saved eastern Y walk."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_graph import _distances, _partition
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.pruned_outward_walk import (
    _nondecreasing_edges,
    _patch_choices,
    _sampled_paths,
)

FOLDER = CASE / 'route_frontier_v1'
PRUNED = CASE / 'pruned_walk_v1/results.json'
PRUNED_SHA = '88b37f0379693c62c6d408f0fba6c178a18c2219755d06ee3342712fea872226'


def _cut(adj, regions, mouths, removed):
    groups = _partition(adj, regions - removed)
    owners = {
        m: next((group[0] for group in groups if support.issubset(group)), None)
        for m, support in mouths.items()
    }
    return dict(
        residual=groups,
        mouth_group=owners,
        separates_all_mouths=None not in owners.values()
        and len(set(owners.values())) == len(mouths),
    )


def route_frontier(
    edges: list[tuple[int, int]],
    exits: list[tuple[int, int]],
    source: int,
    depth: dict[int, int],
    *,
    count: int,
    seed: int,
) -> dict:
    """Classify retained regions by exact exit reachability and count the walkers crossing each boundary."""
    full, mouths = _graph(edges, exits)
    targets = sorted(mouths.keys() - {source})
    if len(targets) != 2 or source not in mouths or count < 0:
        raise ValueError(
            'Expected an entry, two destination mouths and a nonnegative count'
        )
    live = set(depth)
    outgoing, reverse, _ = _nondecreasing_edges(live, edges, depth)
    choices, starts, _, _ = _patch_choices(outgoing, exits, source, targets)
    possible = {m: set(_distances(reverse, live & mouths[m])) for m in targets}
    if (
        not starts
        or not all(possible.values())
        or set(_distances(outgoing, starts)) != live
        or set.union(*possible.values()) != live
    ):
        raise ValueError(
            'Each retained region must be on a route from entry to a destination'
        )
    shared = set.intersection(*possible.values())
    exclusive = {m: possible[m] - shared for m in targets}
    boundaries: dict[int, dict] = {}
    crossing_records = {}
    for m in targets:
        edges_to_exit = []
        for v in sorted(shared):
            for u, n in sorted(Counter(outgoing[v]).items()):
                if u in exclusive[m]:
                    if depth[u] <= depth[v]:
                        raise ValueError(
                            'Committing to an exit requires increasing depth'
                        )
                    edges_to_exit.append(
                        dict(from_region=v, to_region=u, crossing_patches=n, walkers=0)
                    )
                    crossing_records[v, u] = edges_to_exit[-1]
        boundaries[m] = dict(
            crossings=edges_to_exit,
            absorbed_from_shared=dict.fromkeys(sorted(shared & mouths[m]), 0),
            started_exclusive=0,
        )

    exited = dict.fromkeys(targets, 0)
    hits: dict[int, Counter[int]] = {m: Counter() for m in targets}
    longest = 0
    for path, m in _sampled_paths(choices, starts, {}, count, seed):
        visited = set(path)
        if not visited <= possible[m]:
            raise AssertionError('An observed trajectory contradicts exit reachability')
        hits[m].update(visited)
        exited[m] += 1
        longest = max(longest, len(path) - 1)
        if path[0] in exclusive[m]:
            boundaries[m]['started_exclusive'] += 1
        elif path[-1] in shared:
            boundaries[m]['absorbed_from_shared'][path[-1]] += 1
        else:
            # The set of reachable mouths can only shrink along a directed walk.
            i = next(i for i, v in enumerate(path) if v in exclusive[m])
            crossing_records[path[i - 1], path[i]]['walkers'] += 1

    endpoints = {}
    for m, row in boundaries.items():
        endpoints[m] = {edge['from_region'] for edge in row['crossings']} | set(
            row['absorbed_from_shared']
        )
        accounted = (
            row['started_exclusive']
            + sum(row['absorbed_from_shared'].values())
            + sum(edge['walkers'] for edge in row['crossings'])
        )
        if accounted != exited[m]:
            raise AssertionError(
                'Every exiting walker must be accounted for exactly once'
            )
    front = set.union(*endpoints.values())
    missing = {
        m: sorted(possible[m] - hits[m].keys())
        for m in targets
        if possible[m] - hits[m].keys()
    }
    return dict(
        shared=sorted(shared),
        exclusive={m: sorted(ids) for m, ids in exclusive.items()},
        connected_groups=dict(
            shared=_partition(full, shared),
            exclusive={m: _partition(full, ids) for m, ids in exclusive.items()},
        ),
        boundaries=boundaries,
        common_endpoints=sorted(front),
        endpoints_for_both=sorted(set.intersection(*endpoints.values())),
        common_endpoint_groups=_partition(full, front),
        cuts=dict(
            retained=_cut(full, live, mouths, front),
            original=_cut(full, set(full), mouths, front),
        ),
        batch=dict(
            injected=count,
            seed=seed,
            exited=exited,
            max_interior_steps=longest,
            walkers_visiting={m: dict(sorted(c.items())) for m, c in hits.items()},
            missing_memberships=missing,
        ),
    )


def _attach_patch_ids(result: dict, graph: dict) -> None:
    patches: dict[tuple[int, ...], list[int]] = {}
    for patch in graph['patches']:
        if not patch['on_hull'] and len(patch['region_ids']) == 2:
            patches.setdefault(tuple(sorted(patch['region_ids'])), []).append(
                patch['id']
            )
    for row in result['boundaries'].values():
        for edge in row['crossings']:
            pair = tuple(sorted((edge['from_region'], edge['to_region'])))
            edge['patch_ids'] = sorted(patches[pair])
            if len(edge['patch_ids']) != edge['crossing_patches']:
                raise ValueError('The crossing disagrees with its strict patch support')


def replay() -> dict:
    """Replay the same retained graph and seed, evaluating the held-out landmarks last."""
    earlier = _source(PRUNED, PRUNED_SHA)
    original = _source(SOURCE, SOURCE_SHA)['cases'][earlier['case']]
    graph = original['graph']
    comp = next(
        c for c in graph['components'] if c['component_id'] == earlier['component_id']
    )
    edges, exits = _crossings(graph, comp)
    kept = earlier['exit_reachable_control']
    depth = {v: earlier['depth'][str(v)] for v in kept['surviving_regions']}
    prior = kept['batch']
    result = route_frontier(
        edges,
        exits,
        earlier['source'],
        depth,
        count=prior['injected'],
        seed=prior['seed'],
    )
    batch = result['batch']
    if (
        {str(m): n for m, n in batch['exited'].items()} != prior['exited']
        or batch['max_interior_steps'] != prior['max_interior_steps']
        or prior['trapped']
    ):
        raise ValueError(
            'The trajectory replay differs from the recorded trap-free batch'
        )
    _attach_patch_ids(result, graph)
    known = original['evaluation']
    landmarks = {
        'origin': known['held_out']['region_ids'],
        **{name: arm['distal']['region_ids'] for name, arm in known['arms'].items()},
    }
    # Follow-up on the six observed endpoints in this frozen Y. Enumerate
    # subsets of this boundary only, without claiming a global minimum cut.
    full, mouths = _graph(edges, exits)
    front = result['common_endpoints']
    subsets = [
        subset for n in range(len(front) + 1) for subset in combinations(front, n)
    ]
    subset_checks = {}
    for name, nodes in [('retained', set(depth)), ('original', set(full))]:
        subset_checks[name] = dict(
            tested=len(subsets),
            separating=[
                list(subset)
                for subset in subsets
                if _cut(full, nodes, mouths, set(subset))['separates_all_mouths']
            ],
        )
    return dict(
        schema='topomt.benchlab.pruned-route-frontier/1',
        pruned_sha256=PRUNED_SHA,
        graph_sha256=SOURCE_SHA,
        protocol_sha256=sha256((FOLDER / 'protocol.md').read_bytes()).hexdigest(),
        case=earlier['case'],
        probe_A=earlier['probe_A'],
        model_sha256=earlier['model_sha256'],
        component_id=earlier['component_id'],
        mouth_names=earlier['mouth_names'],
        source=earlier['source'],
        input_attribution=earlier['input_attribution'],
        depth=depth,
        landmarks=landmarks,
        endpoint_subset_checks=subset_checks,
        **result,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(), sort_keys=True, indent=1) + '\n')
