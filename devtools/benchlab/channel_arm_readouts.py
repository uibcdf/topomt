"""Join the directed Y arms to full-graph fields and shortest bypasses."""

import argparse
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from devtools.benchlab.graph_arms_study import VOLUME_SHA, VOLUMES, _graph, _source
from devtools.benchlab.junction_graph import _distances
from devtools.benchlab.junction_profile_study import log_volume_ratio
from devtools.benchlab.junction_walk_study import SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.pruned_route_frontier import FOLDER
from devtools.reference_validator.verify._interval import _exact, _Interval

FRONTIER_SHA = 'f1f69729faa3d39fe3af240e11670ee7927bf465d310f13e50947ee46e9d88c4'


def _shortest_support(graph: dict, start: set, end: set) -> tuple[int | None, set]:
    """Return the length and the union of all shortest paths between two mouth supports."""
    forward = _distances(graph, start)
    length = min((forward[v] for v in end if v in forward), default=None)
    if length is None:
        return None, set()
    reverse = _distances(graph, end)
    return length, {
        v for v in forward.keys() & reverse.keys() if forward[v] + reverse[v] == length
    }


def replay() -> dict:
    """Read the frozen fields on the same fine regions without rerunning a walk."""
    route = _source(FOLDER / 'three_entries.json', FRONTIER_SHA)
    profile = _source(VOLUMES, VOLUME_SHA)
    graph = _source(SOURCE, SOURCE_SHA)['cases'][route['case']]['graph']
    component = next(
        c for c in graph['components'] if c['component_id'] == route['component_id']
    )
    adjacency, supports = _graph(*_crossings(graph, component))
    regions = {r['id']: r for r in profile['regions']}
    if (
        profile['model_sha256'] != route['model_sha256']
        or profile['probe_A'] != route['probe_A']
        or profile['source_sha256'] != route['graph_sha256']
        or regions.keys() != adjacency.keys()
    ):
        raise ValueError(
            'The volume, passage and route fields require the same original regions'
        )

    comparison = route['comparison']
    names = profile['mouth_order']
    total = _Interval(*map(Fraction, profile['summed_region_volume_A3']))
    arms = {}
    for name, mouth in route['mouth_names'].items():
        ids = comparison['agreed_arms'][str(mouth)]
        a, b = (i for i, other in enumerate(names) if other != name)
        rows = [regions[v] for v in ids]
        hops = [r['hops'][a] - r['hops'][b] for r in rows]
        q = [r['first_exit'] for r in rows]
        conditional = [p[a] / (p[a] + p[b]) for p in q]
        volume = sum(
            (_Interval(*map(Fraction, r['volume_A3'])) for r in rows), _exact(0)
        )
        arms[name] = dict(
            region_ids=ids,
            remote_pair=[names[a], names[b]],
            hop_difference=[min(hops), max(hops)],
            conditional_first_exit=[min(conditional), max(conditional)],
            volume_A3=[str(volume.lower), str(volume.upper)],
            free_energy_vs_whole_kBT=log_volume_ratio(total, volume),
        )

    (choice,) = comparison['direct_choice_for_all']
    reduced = {
        v: neighbors - {choice} for v, neighbors in adjacency.items() if v != choice
    }
    missing = set(comparison['missing_in_some_entries'])
    pairs = []
    for a, b in combinations(names, 2):
        start, end = (supports[route['mouth_names'][n]] for n in (a, b))
        before, _ = _shortest_support(adjacency, start, end)
        after, bypass = _shortest_support(reduced, start, end)
        pairs.append(
            dict(
                mouths=[a, b],
                original_hops=before,
                bypass_hops=after,
                shortest_bypass_region_ids=sorted(bypass),
                outside_consensus_on_shortest_bypasses=sorted(bypass & missing),
                origin_on_shortest_bypass=bool(
                    bypass.intersection(route['landmarks']['origin'])
                ),
            )
        )
    return dict(
        schema='topomt.benchlab.channel-arm-readouts/1',
        case=route['case'],
        component_id=route['component_id'],
        probe_A=route['probe_A'],
        model_sha256=route['model_sha256'],
        graph_sha256=SOURCE_SHA,
        profiles_sha256=VOLUME_SHA,
        three_entries_sha256=FRONTIER_SHA,
        input_attribution_source='three_entries.json#/input_attribution',
        removed_region=choice,
        arms=arms,
        pairs=pairs,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(replay(), indent=1, sort_keys=True) + '\n')
