"""Replay target-directed downhill fugitive walks on the complete frozen Y."""

import argparse
import gzip
import json
from collections import Counter
from collections.abc import Callable
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.channel_arm_readouts import FRONTIER_SHA
from devtools.benchlab.channel_mouth_sets import directed_mouth_sets
from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_graph import _distances
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.pruned_outward_walk import (
    _nondecreasing_edges,
    _patch_choices,
    _sampled_paths,
)

FOLDER = CASE / 'fugitive_walk_v1'


def _edges(edges):
    return [list(pair) for pair in sorted(edges)]


def downhill_batches(
    edges: list,
    exits: list,
    target: int,
    *,
    count: int,
    seed_base: int,
    write_path: Callable[[bytes], object] | None = None,
) -> dict:
    """Inject through each other opening and absorb only on crossing the target."""
    graph, mouths = _graph(edges, exits)
    if target not in mouths or count < 0 or len(mouths) != 3:
        raise ValueError(
            'This two-source comparison needs three mouths and a nonnegative batch size'
        )
    depth = _distances(graph, mouths[target])
    if depth.keys() != graph.keys():
        raise ValueError('Compute one finite connected channel at a time')
    down, reverse, _ = _nondecreasing_edges(
        set(graph), edges, {v: -d for v, d in depth.items()}
    )
    if set(_distances(reverse, mouths[target])) != set(graph):
        raise ValueError('A finite region has lost every path toward its target')
    sources = sorted(mouths.keys() - {target})
    possible = {s: set(_distances(down, mouths[s])) for s in sources}
    shared = set.intersection(*possible.values())
    uphill, _ = directed_mouth_sets(graph, mouths, target)
    batches = {}
    for source in sources:
        reachable = possible[source]
        permitted = {(v, u) for v in reachable for u in down[v]}
        reversed_up = {
            (u, v)
            for v, neighbors in graph.items()
            for u in neighbors
            if depth[u] >= depth[v] and source in uphill[u]
        }
        if (
            reachable != {v for v in graph if source in uphill[v]}
            or permitted != reversed_up
        ):
            raise AssertionError(
                'The successful uphill paths and downhill paths have unequal supports'
            )
        boundary = [(v, m) for v, m in exits if m in (source, target)]
        choices, starts, _, _ = _patch_choices(down, boundary, source, [target])
        seed = seed_base + 100 * source + target
        lengths: Counter[int] = Counter()
        visits: Counter[int] = Counter()
        crossings: Counter[tuple] = Counter()
        merges: Counter[tuple] = Counter()
        started_shared = stayed_exclusive = absorbed = 0
        digest = sha256()
        example = []
        for index, (route, mouth) in enumerate(
            _sampled_paths(choices, starts, {}, count, seed), 1
        ):
            if mouth != target:
                raise AssertionError('A sampled route reached an unexpected terminal')
            absorbed += 1
            lengths[len(route) - 1] += 1
            visits.update(set(route))
            transitions = list(zip(route, route[1:]))
            crossings.update(transitions)
            if route[0] in shared:
                started_shared += 1
            elif route[-1] not in shared:
                stayed_exclusive += 1
            else:
                merges[next((v, u) for v, u in transitions if u in shared)] += 1
            line = (
                json.dumps(
                    dict(source=source, target=target, walk=index, regions=route),
                    separators=(',', ':'),
                )
                + '\n'
            ).encode()
            digest.update(line)
            if write_path is not None:
                write_path(line)
            if index == 1:
                example = route
        if started_shared + stayed_exclusive + sum(merges.values()) != absorbed:
            raise AssertionError('The merge events do not account for all trajectories')
        batches[source] = dict(
            seed=seed,
            injected=count,
            absorbed=absorbed,
            trapped=count - absorbed,
            possible_regions=sorted(reachable),
            possible_edges=_edges(permitted),
            reverses_uphill_support=True,
            walkers_visiting=dict(sorted(visits.items())),
            length_histogram=dict(sorted(lengths.items())),
            mean_interior_hops=sum(k * n for k, n in lengths.items()) / count
            if count
            else None,
            observed_crossings=[[v, u, n] for (v, u), n in sorted(crossings.items())],
            exclusive_to_shared=[[v, u, n] for (v, u), n in sorted(merges.items())],
            started_shared=started_shared,
            absorbed_before_shared=stayed_exclusive,
            unseen_regions=sorted(reachable - visits.keys()),
            unseen_edges=_edges(permitted - crossings.keys()),
            example=example,
            ordered_paths_sha256=digest.hexdigest(),
        )
    return dict(
        target=target,
        original_regions=len(graph),
        all_reach_target=True,
        shared=sorted(shared),
        batches=batches,
    )


def replay(write_path: Callable[[bytes], object] | None = None) -> dict:
    """Check the full-graph support against the previously frozen eastern uphill run."""
    prior = _source(CASE / 'route_frontier_v1/three_entries.json', FRONTIER_SHA)
    graph = _source(SOURCE, SOURCE_SHA)['cases'][prior['case']]['graph']
    comp = next(
        c for c in graph['components'] if c['component_id'] == prior['component_id']
    )
    target = prior['mouth_names']['east']
    edges, exits = _crossings(graph, comp)
    result = downhill_batches(
        edges, exits, target, count=10000, seed_base=20261208, write_path=write_path
    )
    up = prior['entries'][str(target)]
    if result['shared'] != up['shared']:
        raise ValueError('The historical shared support changed')
    for m, run in result['batches'].items():
        if set(run['possible_regions']) != set(up['shared']).union(
            up['exclusive'][str(m)]
        ):
            raise ValueError('The historical successful routes changed')
    return dict(
        schema='topomt.benchlab.downhill-fugitive/1',
        case=prior['case'],
        graph_sha256=SOURCE_SHA,
        uphill_sha256=FRONTIER_SHA,
        protocol_sha256=sha256((FOLDER / 'protocol.md').read_bytes()).hexdigest(),
        model_sha256=prior['model_sha256'],
        probe_A=prior['probe_A'],
        mouth_names=prior['mouth_names'],
        **result,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--paths', type=Path)
    args = parser.parse_args()
    if args.paths:
        with (
            args.paths.open('wb') as stream,
            gzip.GzipFile(filename='', mode='wb', fileobj=stream, mtime=0) as archive,
        ):
            result = replay(archive.write)
    else:
        result = replay()
    args.output.write_text(json.dumps(result, sort_keys=True, indent=1) + '\n')
