"""Measure two-mouth side-arm controls on the original strict DFN."""

import argparse
import json
from collections import Counter
from itertools import combinations
from pathlib import Path
from typing import Literal

import networkx as nx  # type: ignore[import-untyped]

from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.channel_mouth_sets import directed_mouth_sets
from devtools.benchlab.graph_arms_study import _source
from devtools.benchlab.junction_graph import _incidence, _partition
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.probe_radius_tree import _opening_id
from devtools.benchlab.side_arm_reference import BLIND, PAIRS, REJOINED, STATES, fixture
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed, scientific_call
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result

REF_SHA = {
    'blind': '0ba649a10c8cefc753b2b0cffb43ba4c2077aeae9587f17c07204ca36832feb7',
    'rejoined': '1c46dc2cdf063e4a7af2fa47e07f3d0dc11c828f8342fc9c0f84ef026abdd915',
    'blind_left_blocked': 'aa33cabb85b182b276ec2fc8116b75fe17b533c1fcbeec80af661183d6d56c4e',
    'rejoined_left_blocked': '0e3936fdabd096d29ac163c88e5bb57c6bfac2faba93a7835538190c670e2f2e',
}


def simple_transit(
    adjacency: dict[int, set[int]], mouths: dict[int, set[int]]
) -> set[int]:
    """Return regions on at least one simple path between the two absorbing mouths."""
    if len(mouths) != 2 or any(
        not s or not s <= adjacency.keys() for s in mouths.values()
    ):
        raise ValueError('Simple transit needs two supported mouths')
    graph = nx.Graph(adjacency)
    terminals = ('inlet', 'outlet')
    for marker, support in zip(terminals, mouths.values(), strict=True):
        graph.add_edges_from((marker, v) for v in support)
    # Closing any simple inlet–outlet path makes a cycle through this edge.
    graph.add_edge(*terminals)
    block = next(b for b in nx.biconnected_components(graph) if set(terminals) <= b)
    return set(adjacency).intersection(block)


def _component(graph, row):
    adj, edges, mouths = _incidence(graph, row)
    uphill = {}
    choices = set()
    for inlet in sorted(mouths):
        labels, steps = directed_mouth_sets(adj, mouths, inlet)
        uphill[inlet] = sorted(v for v, exits in labels.items() if exits)
        choices.update(v for v, options in steps.items() if len(options) >= 2)
    transit = (
        scientific_call('networkx', simple_transit, adj, mouths)
        if len(mouths) == 2
        else None
    )
    pieces = None
    if transit is not None:
        pieces = [
            dict(
                region_ids=part,
                transit_neighbors=sorted(
                    transit.intersection(u for v in part for u in adj[v])
                ),
            )
            for part in _partition(adj, adj.keys() - transit)
        ]
    return dict(
        id=row['id'],
        region_ids=sorted(adj),
        edges=list(edges.values()),
        mouths={m: sorted(s) for m, s in mouths.items()},
        uphill=uphill,
        simple_transit_region_ids=sorted(transit) if transit is not None else None,
        off_transit_pieces=pieces,
        degree_three_choices=sorted(choices),
        extent_status='requires_at_least_three_mouths'
        if len(mouths) < 3
        else 'outside_study',
    )


@attributed('dfnd')
def observe(state: str, *, backend: Literal['python', 'rust']) -> dict:
    """Measure graph support without landmarks, then compare all seven held-out points."""
    model, cfg, _ = fixture(state)
    folder = REJOINED if state.startswith('rejoined') else BLIND
    name = (
        'left_blocked_reference_v1.json'
        if state.endswith('_blocked')
        else 'reference_v1.json'
    )
    ref = _source(folder / name, REF_SHA[state])
    return _observe_model(state, backend, model, cfg, ref, REF_SHA[state])


def _observe_model(state, backend, model, cfg, ref, ref_sha, *, depth_tree=False):
    network, result = native_result(model, backend=backend)
    topo = _topography_from_dfnd_result(None, network, result)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    components = [_component(graph, c) for c in graph['components']]
    if depth_tree:
        for comp in components:
            comp['tree'] = data.analyze_component(comp['id']).bottom_up()
    cells = {c['tetrahedron_id']: c['atom_indices'] for c in graph['cells']}
    regions = [
        dict(
            id=n['id'],
            tetrahedron_id=n['tetrahedron_id'],
            atom_indices=cells[n['tetrahedron_id']],
            witness_nm=n['witness_nm'],
        )
        for n in graph['nodes']
    ]
    public = _check_public(topo, graph)
    families = [
        dict(
            family=f.feature_type,
            component_id=getattr(f, 'component_id'),
            region_ids=getattr(f, 'region_ids'),
            child_mouth_keys=sorted(
                getattr(m, 'external_link_key') for m in topo.children_of(f.feature_id)
            ),
            motifs=dict(Counter(m['motif_type'] for m in getattr(f, 'motifs'))),
        )
        for f in topo.values()
        if f.feature_type != 'mouth'
    ]

    # The independent reference and coordinates first enter at evaluation.
    anchors = {}
    for label, site in cfg['anchors'].items():
        pos = puw.quantity([v * cfg['spacing_nm'] for v in site], 'nm')
        x = locate_anchor(data, pos, backend=backend)
        anchors[label] = {
            k: x[k]
            for k in (
                'anchor_nm',
                'fit',
                'access',
                'region_ids',
                'component_id',
                'patch_ids',
            )
        }
        anchors[label]['mouth'] = _opening_id(x)
    connected = {
        a + '_' + b: anchors[a]['component_id'] == anchors[b]['component_id']
        if all(anchors[v]['component_id'] is not None for v in (a, b))
        else None
        for a, b in PAIRS
    }
    free = [v for v, x in ref['locations'].items() if x['point_state'] == 'free']
    mouth_ids = [anchors[m]['mouth'] for m in ('west', 'east')]
    distal = set(anchors['distal']['region_ids'])
    channel = next(
        (
            c
            for c in components
            if c['mouths'] and c['id'] == anchors['west']['component_id']
        ),
        None,
    )
    membership = None
    if channel is not None and len(channel['mouths']) == 2:
        membership = dict(
            incident_regions=sorted(distal),
            simple_transit=sorted(
                distal.intersection(channel['simple_transit_region_ids'])
            ),
            uphill={
                m: sorted(distal.intersection(ids))
                for m, ids in channel['uphill'].items()
            },
        )
    agreement = dict(
        model=model.digest == ref['model_sha256'],
        components=len(components) == ref['regions'],
        openings=len(graph['openings']) == ref['openings'],
        named_mouths=None not in mouth_ids and len(set(mouth_ids)) == 2,
        named_fit=all(
            (anchors[n]['fit'] == 'free' and anchors[n]['component_id'] is not None)
            if loc['point_state'] == 'free'
            else (
                loc['point_state'] == 'blocked' and anchors[n]['access'] == 'excluded'
            )
            for n, loc in ref['locations'].items()
        ),
        named_partition=all(
            (anchors[a]['component_id'] == anchors[b]['component_id'])
            == (ref['locations'][a]['region_id'] == ref['locations'][b]['region_id'])
            for a, b in combinations(free, 2)
        ),
        named_paths=connected == ref['connected'],
    )
    return dict(
        state=state,
        backend=backend,
        probe_nm=float(model.probe),
        reference_sha256=ref_sha,
        model_sha256=model.digest,
        result_key=data.dfn.parameters['result_key'],
        source_attribution=data.attribution,
        public_features=dict(public),
        public_parents=families,
        components=components,
        regions=regions,
        anchors=anchors,
        connected=connected,
        distal_membership=membership,
        agreement=agreement,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('state', choices=STATES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(observe(args.state, backend=args.backend), sort_keys=True, indent=1)
        + '\n'
    )
