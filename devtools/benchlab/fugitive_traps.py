"""Compare unpruned uphill outcomes with the reverse support of downhill routes."""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.channel_arm_readouts import FRONTIER_SHA
from devtools.benchlab.fugitive_walk import FOLDER
from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_graph import _distances, _plateaus
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.outward_walk import route_costs
from devtools.benchlab.pruned_outward_walk import (
    _nondecreasing_edges,
    _patch_choices,
    _sampled_paths,
)


def _outcomes(group, choices, known, outcomes):
    """Solve the small rational absorbing block for one nonclosed plateau."""
    n = len(group)
    local = {v: i for i, v in enumerate(group)}
    rows = [[F(0) for _ in range(n + len(outcomes))] for v in group]
    for i, v in enumerate(group):
        row = rows[i]
        row[i] += len(choices[v])
        for u, m in choices[v]:
            if m is not None:
                row[n + outcomes.index(f'mouth_{m}')] += 1
            elif u in local:
                row[local[u]] -= 1
            else:
                for j, q in enumerate(known[u], n):
                    row[j] += q
    for i in range(n):
        j = next(j for j in range(i, n) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        pivot = rows[i][i]
        rows[i] = [x / pivot for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[i]:
                factor = row[i]
                rows[j] = [x - factor * y for x, y in zip(row, rows[i])]
    return {v: row[n:] for v, row in zip(group, rows)}


def analyze_traps(
    edges: list, exits: list, entry: int, *, count: int, seed: int
) -> dict:
    """Classify all original regions and verify the exact probability of every fate."""
    graph, mouths = _graph(edges, exits)
    if entry not in mouths or len(mouths) < 2:
        raise ValueError('Provide an entry and at least one other mouth')
    depth = _distances(graph, mouths[entry])
    if graph.keys() != depth.keys() or count < 0:
        raise ValueError('Use a connected graph and a nonnegative sample size')
    up, reverse, _ = _nondecreasing_edges(set(graph), edges, depth)
    targets = sorted(mouths.keys() - {entry})
    choices, starts, _, _ = _patch_choices(up, exits, entry, targets)
    levels = _plateaus(graph, depth)
    traps = sorted(
        g
        for groups in levels.values()
        for g in groups
        if all(m is None and depth[u] == depth[v] for v in g for u, m in choices[v])
    )
    trap_of = {v: g[0] for g in traps for v in g}
    fate_supports = {f'mouth_{m}': mouths[m] for m in targets}
    fate_supports.update({f'trap_{g[0]}': set(g) for g in traps})
    outcomes = list(fate_supports)
    basins = {name: set(_distances(reverse, s)) for name, s in fate_supports.items()}
    can_exit = set().union(*(basins[f'mouth_{m}'] for m in targets))
    can_fail = set().union(*(basins[f'trap_{g[0]}'] for g in traps))
    forced = set(graph) - can_exit
    remote = set().union(*(mouths[m] for m in targets))
    costs, successor = route_costs(graph, depth, remote)
    if forced != {v for v, cost in costs.items() if cost[0] > 0}:
        raise AssertionError('Retreat distances disagree with directed reachability')
    escapes = {}
    for v in sorted(forced):
        path = [v]
        while path[-1] not in remote:
            path.append(successor[path[-1]])
        retreats = sum(depth[b] < depth[a] for a, b in zip(path, path[1:]))
        if retreats != costs[v][0]:
            raise AssertionError('The escape witness has the wrong number of backsteps')
        escapes[v] = dict(backsteps=retreats, path=path)
    probabilities: dict[int, list[F]] = {}
    for k in sorted(levels, reverse=True):
        for g in levels[k]:
            if g[0] in trap_of:
                certain = [F(name == f'trap_{g[0]}') for name in outcomes]
                probabilities.update(dict.fromkeys(g, certain))
            else:
                probabilities.update(_outcomes(g, choices, probabilities, outcomes))
    for v, q in probabilities.items():
        if sum(q) != 1 or any(
            p < 0 or (p > 0) != (v in basins[n]) for n, p in zip(outcomes, q)
        ):
            raise AssertionError(
                'Absorption probabilities disagree with exact graph reachability'
            )
        if v not in trap_of:
            for j, n in enumerate(outcomes):
                mass = sum(
                    (probabilities[u][j] if m is None else F(n == f'mouth_{m}'))
                    for u, m in choices[v]
                )
                if mass != len(choices[v]) * q[j]:
                    raise AssertionError(
                        'The rational solution fails its one-step equation'
                    )

    counts: Counter[str] = Counter()
    lost: Counter[tuple] = Counter()
    already_forced = 0
    for path, m in _sampled_paths(choices, starts, trap_of, count, seed):
        name = f'mouth_{m}' if m is not None else f'trap_{trap_of[path[-1]]}'
        counts[name] += 1
        if m is None:
            if path[0] in forced:
                already_forced += 1
            else:
                lost[next((v, u) for v, u in zip(path, path[1:]) if u in forced)] += 1
    boundaries = sorted({(v, u) for v in can_exit for u in up[v] if u in forced})
    if sum(lost.values()) + already_forced != sum(
        counts[n] for n in outcomes if n.startswith('trap_')
    ):
        raise AssertionError('Every trapped trajectory must be accounted for')
    return dict(
        entry=entry,
        seed=seed,
        count=count,
        trap_cores=traps,
        forced_feeders=sorted(forced - trap_of.keys()),
        mixed=sorted(can_exit & can_fail),
        escape_only=sorted(can_exit - can_fail),
        outside_downhill_support=sorted(forced),
        escape_with_retreat=escapes,
        failure_crossings=[[v, u, lost[v, u]] for v, u in boundaries],
        started_forced=already_forced,
        basins={k: sorted(v) for k, v in basins.items()},
        probabilities={
            v: {n: str(p) for n, p in zip(outcomes, q) if p}
            for v, q in probabilities.items()
        },
        inlet_probabilities={
            n: str(sum((probabilities[v][j] for v in starts), F(0)) / len(starts))
            for j, n in enumerate(outcomes)
        },
        observed={n: counts[n] for n in outcomes},
    )


def replay() -> dict:
    """Check the three orientations and the two archived downhill samples."""
    raw = (FOLDER / 'results.json').read_bytes()
    downhill = json.loads(raw)
    if downhill['graph_sha256'] != SOURCE_SHA:
        raise ValueError('The downhill routes describe a different graph')
    graph = _source(SOURCE, SOURCE_SHA)['cases'][downhill['case']]['graph']
    comp = next(
        c for c in graph['components'] if downhill['target'] in c['opening_ids']
    )
    edges, exits = _crossings(graph, comp)
    frontier = _source(CASE / 'route_frontier_v1/three_entries.json', FRONTIER_SHA)
    runs = {}
    for name, profile in frontier['entries'].items():
        entry = int(name)
        run = analyze_traps(edges, exits, entry, count=10000, seed=20261208 + entry)
        viable = set(profile['shared']).union(*profile['exclusive'].values())
        if set(run['probabilities']) - viable != set(run['outside_downhill_support']):
            raise ValueError(
                'Closed-class analysis disagrees with directed route supports'
            )
        runs[entry] = run
    result = runs.pop(downhill['target'])
    reached = set().union(
        *(r['possible_regions'] for r in downhill['batches'].values())
    )
    if (
        set(result['outside_downhill_support'])
        != set(result['probabilities']) - reached
    ):
        raise ValueError(
            'The downhill complement disagrees with the unpruned uphill calculation'
        )
    return dict(
        schema='topomt.benchlab.fugitive-traps/1',
        case=downhill['case'],
        probe_A=downhill['probe_A'],
        graph_sha256=SOURCE_SHA,
        three_entry_sha256=FRONTIER_SHA,
        downhill_sha256=sha256(raw).hexdigest(),
        protocol_sha256=sha256(
            (FOLDER / 'trap_comparison.md').read_bytes()
        ).hexdigest(),
        **result,
        other_entries=runs,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(), sort_keys=True, indent=1) + '\n')
