"""Replay the bottom-up sweep on frozen side arms, the Y and its bent control."""

import argparse
import gzip
import json
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.bottom_up import bottom_up

LAB = Path(__file__).resolve().parents[2] / 'docs/content/benchlab/synthetic'
BLIND = LAB / 'channel_with_blind_side_arm'
OUTPUT = BLIND / 'bottom_up_v1.json.gz'
SOURCES = {
    BLIND
    / 'blind_dfnd_v1.json.gz': '41aa0682f7dd49d3fe5f05485caa43c8b9c9ff9f266fe1aa45a2411658dd0c8b',
    LAB
    / 'channel_with_rejoining_side_arm/rejoined_dfnd_v1.json.gz': '41db1edb6b9133ae2c69cc45cd1e7512cd8526beb87c59070c9ad28714fc5dea',
    LAB
    / 'branched_tube_y/junction_v1/observations.json': 'b2f5265f18f8fd9964820b4b8535b9f6a6d7e12ace0f5da73d4b4570d838f23b',
}


def _component(cid, ids, edges, mouths):
    adj = {i: set() for i in ids}
    for edge in edges:
        a, b = edge['region_ids']
        adj[a].add(b)
        adj[b].add(a)
    tree = bottom_up(adj, {v for members in mouths.values() for v in members})
    return dict(
        id=cid, region_ids=sorted(adj), mouths=mouths, transitions=edges, tree=tree
    )


def _evaluate(comp, anchors, off_transit=None):
    levels = comp['tree']['levels'] or []
    evaluations = {}
    for name, point in anchors.items():
        if point['component_id'] != comp['id']:
            continue
        ids = set(point['region_ids'])
        if not ids or not ids <= set(comp['region_ids']):
            raise ValueError('A saved anchor lacks its finite-region support')
        layers = [
            (r['depth'], g)
            for r in levels
            for g in r['groups']
            if ids <= set(g['region_ids'])
        ]
        hits = [
            v
            for r in levels
            for g in r['groups']
            if g['event'] == 'birth'
            for v in g['region_ids']
            if v in ids
        ]
        evaluations[name] = dict(
            region_ids=sorted(ids),
            birth_region_ids=sorted(hits),
            whole_group_depth=layers[0][0] if layers else None,
            whole_group_peaks=layers[0][1]['peaks'] if layers else None,
        )
    comp['anchors'] = evaluations
    comp['through_route_complement'] = (
        None
        if off_transit is None
        else [
            dict(
                region_ids=p['region_ids'],
                matching_depths=[
                    row['depth']
                    for row in levels
                    if any(g['region_ids'] == p['region_ids'] for g in row['groups'])
                ],
            )
            for p in off_transit
        ]
    )


def _side(runs):
    source = runs['python']
    if any(
        source[k] != runs['rust'][k]
        for k in ('components', 'anchors', 'regions', 'model_sha256', 'result_key')
    ):
        raise ValueError(
            'The two frozen backends disagree on the source graph or held-out positions'
        )
    components = []
    for c in source['components']:
        row = _component(c['id'], c['region_ids'], c['edges'], c['mouths'])
        _evaluate(row, source['anchors'], c['off_transit_pieces'])
        components.append(row)
    return dict(
        components=components,
        probe_A=10 * source['probe_nm'],
        regions=source['regions'],
        model_sha256=source['model_sha256'],
        result_key=source['result_key'],
        input_attribution=source['source_attribution'],
        through_route_attribution=source['scientific_attribution'],
    )


def _tube(case):
    graph = case['graph']
    anchors = dict(center=case['evaluation']['held_out'])
    anchors.update(
        {n: a['distal'] for n, a in case['evaluation'].get('arms', {}).items()}
    )
    components = []
    for c in graph['components']:
        cid = c['component_id']
        mouths = {m: field['seeds'] for m, field in c['per_opening'].items()}
        ids = [r['id'] for r in graph['regions'] if r['component_id'] == cid]
        row = _component(cid, ids, c['transitions'], mouths)
        depths = {int(v): d for v, d in c['nearest_depth'].items()}
        if row['tree']['depths'] != depths or any(
            [g['region_ids'] for g in a['groups']]
            != [g['region_ids'] for g in b['groups']]
            or a['depth'] != b['depth']
            for a, b in zip(row['tree']['levels'][1:], c['depth_tree'], strict=True)
        ):
            raise ValueError(
                'A bottom-up cut disagrees with the previously stored DFN partition'
            )
        _evaluate(row, anchors)
        components.append(row)
    return dict(
        components=components,
        probe_A=case['probe_A'],
        regions=graph['regions'],
        model_sha256=case['model_sha256'],
        result_key=case['result_key'],
        input_attribution=case['scientific_attribution'],
    )


def study() -> dict:
    """Build the bottom-up readouts using only the three versioned DFN records."""
    cases = {}
    for path, digest in SOURCES.items():
        raw = path.read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f'Unexpected graph digest for {path.name}')
        if path.suffix == '.gz':
            profiles = {
                n: _side(runs) for n, runs in json.loads(gzip.decompress(raw)).items()
            }
        else:
            profiles = {n: _tube(case) for n, case in json.loads(raw)['cases'].items()}
        for profile in profiles.values():
            profile.update(source_sha256=digest, source=str(path.relative_to(LAB)))
        cases.update(profiles)
    adj: dict[int, set[int]] = {i: set() for i in range(19)}
    for arm in (range(15), [8, 15, 16, 17, 18]):
        for a, b in pairwise(arm):
            adj[a].add(b)
            adj[b].add(a)
    return dict(
        schema='topomt.benchlab.bottom-up/1', example=bottom_up(adj, {0}), cases=cases
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    raw = (json.dumps(study(), sort_keys=True, indent=1) + '\n').encode()
    args.output.write_bytes(
        gzip.compress(raw, mtime=0) if args.output.suffix == '.gz' else raw
    )
