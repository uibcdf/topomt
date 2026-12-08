"""Compare held-out physical controls with depth cuts and disjoint strict routes."""

import argparse
import gzip
import json
from itertools import pairwise
from pathlib import Path
from typing import Literal

import networkx as nx  # type: ignore[import-untyped]

from devtools.benchlab.graph_arms_study import _source
from devtools.benchlab.side_arm_study import _observe_model
from devtools.benchlab.wide_side_window import CASE, fixture
from topomt._ackredit import attributed, scientific_call

REF_SHA = 'a62592c394df92f95737e0c97718b2be5d71141ad45656336a077468982ba89a'


def _routes(channel, anchors):
    # A directed attachment for each named point prevents a route from
    # making an artificial transit between two regions incident to that point.
    graph = nx.DiGraph()
    edges = {tuple(e['region_ids']): e for e in channel['edges']}
    for a, b in edges:
        graph.add_edge(a, b)
        graph.add_edge(b, a)
    for prefix in ('left', 'middle'):
        below, above = prefix + '_below', prefix + '_above'
        graph.add_edge('start', below)
        graph.add_edges_from((below, v) for v in anchors[below]['region_ids'])
        graph.add_edges_from((v, above) for v in anchors[above]['region_ids'])
        graph.add_edge(above, 'end')
    try:
        paths = list(nx.node_disjoint_paths(graph, 'start', 'end'))
    except nx.NetworkXNoPath:
        return []
    result = []
    for path in paths:
        regions = path[2:-2]
        result.append(
            dict(
                below=path[1],
                above=path[-2],
                region_ids=regions,
                crossings=[edges[tuple(sorted((a, b)))] for a, b in pairwise(regions)],
            )
        )
    return sorted(result, key=lambda p: p['below'])


@attributed('dfnd')
def observe(state: str, *, backend: Literal['python', 'rust']) -> dict:
    """Build graph descriptors first and then locate the registered points."""
    model, cfg = fixture(state)
    ref = _source(CASE / 'reference_v1.json', REF_SHA)[state]
    out = _observe_model(state, backend, model, cfg, ref, REF_SHA, depth_tree=True)
    anchors = out['anchors']
    channel = next(
        c for c in out['components'] if c['id'] == anchors['west']['component_id']
    )
    out['routes'] = scientific_call('networkx', _routes, channel, anchors)
    distal = set(anchors['distal']['region_ids'])
    trunk = {
        n: set(anchors[n]['region_ids'])
        for n in ('left_root', 'middle_root', 'right_root')
    }
    for c in out['components']:
        levels = c['tree']['levels'] or []
        c['distal_groups'] = [
            dict(
                depth=level['depth'],
                group=g['id'],
                size=len(g['region_ids']),
                event=g['event'],
                peaks=g['peaks'],
                trunk_points=sorted(
                    n for n, s in trunk.items() if s.intersection(g['region_ids'])
                ),
            )
            for level in levels
            for g in level['groups']
            if distal and distal.issubset(g['region_ids'])
        ]
        c['off_transit_matches'] = [
            dict(
                region_ids=p['region_ids'],
                depths=[
                    level['depth']
                    for level in levels
                    if any(g['region_ids'] == p['region_ids'] for g in level['groups'])
                ],
            )
            for p in (c['off_transit_pieces'] or [])
        ]
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument(
        '--backends', nargs='+', choices=('python', 'rust'), required=True
    )
    args = parser.parse_args()
    runs = {
        s: {b: observe(s, backend=b) for b in args.backends}
        for s in ('wide', 'plugged')
    }
    raw = (json.dumps(runs, indent=1, sort_keys=True) + '\n').encode()
    args.output.write_bytes(
        gzip.compress(raw, mtime=0) if args.output.suffix == '.gz' else raw
    )
