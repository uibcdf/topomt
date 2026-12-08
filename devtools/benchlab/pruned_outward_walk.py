"""Repeat the eastern Y entry on successively pruned nondecreasing graphs."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
from random import Random

from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_graph import _distances, _partition
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.outward_walk_study import PRIMARY_SHA

FOLDER = CASE / 'pruned_walk_v1'


def _peel(neighbors, depth, terminals):
    surviving = set(neighbors)
    rounds = []
    while True:
        removed = sorted(
            v
            for v in surviving - terminals
            if not any(u in surviving and depth[u] >= depth[v] for u in neighbors[v])
        )
        if not removed:
            return surviving, rounds
        rounds.append(removed)
        surviving.difference_update(removed)


def _sampled_paths(choices, starts, trap_of, count, seed):
    """Yield one region path and its exit, or None on entry into a closed group."""
    rng = Random(seed)
    for _ in range(count):
        v = starts[rng.randrange(len(starts))]
        path = [v]
        while v not in trap_of:
            u, mouth = choices[v][rng.randrange(len(choices[v]))]
            if mouth is not None:
                yield path, mouth
                break
            v = u
            path.append(v)
        else:
            yield path, None


def _sample(choices, starts, targets, trap_of, count, seed):
    if not starts:
        return None
    exited = dict.fromkeys(targets, 0)
    trapped = Counter()
    longest = 0
    for path, mouth in _sampled_paths(choices, starts, trap_of, count, seed):
        if mouth is None:
            trapped[trap_of[path[-1]]] += 1
        else:
            exited[mouth] += 1
        longest = max(longest, len(path) - 1)
    if sum(exited.values()) + sum(trapped.values()) != count:
        raise AssertionError('Every injected walker needs an outcome')
    return dict(
        injected=count,
        seed=seed,
        exited=exited,
        trapped=sum(trapped.values()),
        trapped_by_group=dict(sorted(trapped.items())),
        max_interior_steps=longest,
    )


def _nondecreasing_edges(surviving, edges, depth):
    outgoing = {v: [] for v in surviving}
    reverse = {v: set() for v in surviving}
    level = {v: set() for v in surviving}
    for a, b in edges:
        if a not in surviving or b not in surviving:
            continue
        for v, u in ((a, b), (b, a)):
            if depth[u] >= depth[v]:
                outgoing[v].append(u)
                reverse[u].add(v)
            if depth[u] == depth[v]:
                level[v].add(u)
    return outgoing, reverse, level


def _patch_choices(outgoing, exits, source, targets):
    # Preserve one vote per patch, including parallel crossings and hull patches.
    choices = {v: [(u, None) for u in sorted(adj)] for v, adj in outgoing.items()}
    destination = set()
    starts = []
    patch_counts = dict.fromkeys([source, *targets], 0)
    for v, m in sorted(exits):
        if v not in outgoing:
            continue
        patch_counts[m] += 1
        if m == source:
            starts.append(v)
        else:
            choices[v].append((None, m))
            destination.add(v)
    return choices, starts, destination, patch_counts


def _measure(surviving, edges, exits, source, depth, count, seed):
    targets = sorted({m for _, m in exits if m != source})
    outgoing, reverse, level = _nondecreasing_edges(surviving, edges, depth)
    choices, starts, destination, patch_counts = _patch_choices(
        outgoing, exits, source, targets
    )

    # Any recurrent class has constant depth. A connected level group is
    # closed precisely when it has neither a higher successor nor a hull exit.
    closed = [
        g
        for g in _partition(level, surviving)
        if destination.isdisjoint(g)
        and not any(depth[u] > depth[v] for v in g for u in outgoing[v])
    ]
    trap_of = {v: g[0] for g in closed for v in g}
    can_exit = set(_distances(reverse, destination))
    if bool(surviving - can_exit) != bool(closed) or not can_exit.isdisjoint(trap_of):
        raise AssertionError('Closed groups disagree with reverse reachability')
    if set(_distances(outgoing, starts)) != surviving:
        raise AssertionError('A retained region is unreachable from the entry')
    return dict(
        surviving_regions=sorted(surviving),
        surviving_patch_counts=patch_counts,
        closed_groups=closed,
        regions_without_exit=sorted(surviving - can_exit),
        all_exit_reachable=can_exit == surviving,
        batch=_sample(choices, starts, targets, trap_of, count, seed),
    )


def compare_pruning(
    edges: list[tuple[int, int]],
    exits: list[tuple[int, int]],
    source: int,
    *,
    count: int,
    seed: int,
) -> dict:
    """Compare a terminal-preserving peel, an interior-only peel and reachability."""
    adj, mouths = _graph(edges, exits)
    if source not in mouths or len(mouths) < 2 or count < 0:
        raise ValueError(
            'Provide an entry, at least one destination and a nonnegative count'
        )
    depth = _distances(adj, mouths[source])
    if depth.keys() != adj.keys():
        raise ValueError('The input must be one connected finite channel')
    terminals = {v for v, m in exits if m != source}
    keep, peeled = _peel(adj, depth, terminals)
    local = _measure(keep, edges, exits, source, depth, count, seed)
    bare, bare_rounds = _peel(adj, depth, set())
    interior = (
        local
        if bare == keep
        else _measure(bare, edges, exits, source, depth, count, seed)
    )
    good = keep.difference(local['regions_without_exit'])
    control = None
    if good != keep:
        control = _measure(good, edges, exits, source, depth, count, seed)
        if not control['all_exit_reachable']:
            raise AssertionError('Reverse filtering must preserve a route to an exit')
    return dict(
        original_region_count=len(adj),
        depth=depth,
        original_patch_counts=dict(sorted(Counter(m for _, m in exits).items())),
        with_exit_patches=dict(local, removed_rounds=peeled),
        interior_only=dict(interior, removed_rounds=bare_rounds),
        exit_reachable_control=control,
    )


def replay() -> dict:
    """Bind the seeded batches to the previously measured three-mouth channel."""
    original = _source(SOURCE, SOURCE_SHA)['cases']['branched_tube_y']
    earlier = _source(CASE / 'outward_walk_v1/results.json', PRIMARY_SHA)['cases'][
        'branched_tube_y'
    ]
    names = earlier['mouth_names']
    graph = original['graph']
    comp = next(
        c for c in graph['components'] if c['component_id'] == earlier['component_id']
    )
    edges, exits = _crossings(graph, comp)
    data = compare_pruning(edges, exits, names['east'], count=10000, seed=20261209)
    saved_depth = comp['per_opening'][str(names['east'])]['depth']
    if data['depth'] != {int(k): v for k, v in saved_depth.items()}:
        raise ValueError('The eastern depth labels changed')
    return dict(
        schema='topomt.benchlab.pruned-outward-walk/1',
        graph_sha256=SOURCE_SHA,
        earlier_walk_sha256=PRIMARY_SHA,
        protocol_sha256=sha256((FOLDER / 'protocol.md').read_bytes()).hexdigest(),
        case='branched_tube_y',
        model_sha256=original['model_sha256'],
        probe_A=original['probe_A'],
        component_id=earlier['component_id'],
        mouth_names=names,
        source=names['east'],
        input_attribution=earlier['input_attribution'],
        **data,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(), sort_keys=True, indent=1) + '\n')
