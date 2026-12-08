"""Replay branch fronts and equal-patch walks from frozen strict DFND graphs."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from math import dist
from pathlib import Path

from devtools.benchlab.junction_walk import analyze_network

CASE = (
    Path(__file__).resolve().parents[2]
    / 'docs/content/benchlab/synthetic/branched_tube_y'
)
SOURCE = CASE / 'junction_v1/observations.json'
PROTOCOL = CASE / 'junction_walk_v1/protocol.md'
SOURCE_SHA = 'b2f5265f18f8fd9964820b4b8535b9f6a6d7e12ace0f5da73d4b4570d838f23b'


def _crossings(graph, comp):
    ids = set(map(int, comp['nearest_depth']))
    if any(ids.intersection(s['region_ids']) for s in graph['seams']):
        raise ValueError('The frozen equal-patch study requires a seam-free component')
    patch_mouth = {}
    for opening in graph['openings']:
        if opening['component_id'] == comp['component_id']:
            for patch in opening['patch_ids']:
                if patch in patch_mouth:
                    raise ValueError('A hull patch belongs to multiple openings')
                patch_mouth[patch] = opening['id']
    edges, exits = [], []
    seen = set()
    for patch in graph['patches']:
        regions = patch['region_ids']
        if ids.isdisjoint(regions):
            continue
        if not ids.issuperset(regions):
            raise ValueError('Patch spans different finite components')
        if patch['on_hull'] and len(regions) == 1 and patch['id'] in patch_mouth:
            exits.append((regions[0], patch_mouth[patch['id']]))
            seen.add(patch['id'])
        elif not patch['on_hull'] and len(regions) == 2:
            edges.append(tuple(regions))
        else:
            raise ValueError('Unresolved crossing in a frozen seam-free input')
    if seen != set(patch_mouth) or set(patch_mouth.values()) != set(
        comp['opening_ids']
    ):
        raise ValueError('Incomplete opening patches')
    return edges, exits


def _angstroms(point_nm):
    return [float(10 * Fraction(x)) for x in point_nm]


def _evaluation(comp, result, original, coordinates):
    origin = original['held_out']
    center = _angstroms(origin['point_nm'])
    held_out = set(origin['region_ids'])
    fine = result['fine']['entropy_max_ids']
    macro = set(result['macro']['entropy_max_ids'])
    lifted = [v for g in result['groups'] if g[0] in macro for v in g]
    fronts = result['fronts']
    names = {k: p['opening_id'] for k, p in original['opening_witnesses'].items()}
    arms = {}
    for name, info in original.get('arms', {}).items():
        states = info['distal']['region_ids']
        in_own_arm = bool(states) and set(states).issubset(
            fronts['arms'][str(names[name])]
        )
        arms[name] = dict(
            region_ids=states,
            opening=names[name],
            in_own_residual_component=in_own_arm,
            matched_front_arm=in_own_arm if fronts['separates'] else None,
        )

    def distances(support):
        return [dist(center, coordinates[i]) for i in support]

    return dict(
        reference_A=center,
        reference_region_ids=sorted(held_out),
        opening_names=names,
        distal_arms=arms,
        earlier_hop_region_ids=comp['optimal_region_ids'],
        fine_best_witness_distances_A=distances(fine),
        macro_best_region_ids=lifted,
        macro_best_witness_distances_A=distances(lifted),
        front_contains_reference=bool(held_out)
        and held_out.issubset(fronts['band_ids']),
        front_witness_distances_A=distances(fronts['band_ids']),
    )


def replay() -> dict:
    """Compute both graph representations and compare them with saved physical anchors.

    Returns
    -------
    dict
        Walks on every finite component, their attribution source and anchor checks.

    Raises
    ------
    ValueError
        If the frozen input differs or its component and layer incidence cannot
        be reproduced.
    """
    raw = SOURCE.read_bytes()
    if sha256(raw).hexdigest() != SOURCE_SHA:
        raise ValueError('Unexpected source DFND observations')
    cases = {}
    for name, case in json.loads(raw)['cases'].items():
        graph = case['graph']
        coords = {n['id']: _angstroms(n['witness_nm']) for n in graph['regions']}
        components = {}
        for comp in graph['components']:
            regions = set(map(int, comp['nearest_depth']))
            result = analyze_network(*_crossings(graph, comp))
            expected = sorted(
                g
                for cut in comp['depth_tree']
                for c in cut['groups']
                for g in c['plateaus']
            )
            if result['groups'] != expected or set(result['fine']['ids']) != regions:
                raise ValueError('Finite regions or connected depth layers differ')
            result['witness_A'] = [coords[i] for i in result['fine']['ids']]
            if case['evaluation']['held_out']['component_id'] == comp['component_id']:
                result['evaluation'] = _evaluation(
                    comp, result, case['evaluation'], coords
                )
            components[str(comp['component_id'])] = result
        cases[name] = dict(
            probe_A=case['probe_A'],
            components=components,
            model_sha256=case['model_sha256'],
            input_attribution=case['scientific_attribution'],
        )
    return dict(
        schema='topomt.benchlab.junction-first-exit/1',
        source_sha256=SOURCE_SHA,
        protocol_sha256=sha256(PROTOCOL.read_bytes()).hexdigest(),
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='Destination JSON file')
    output = parser.parse_args().output
    output.write_text(
        json.dumps(replay(), sort_keys=True, allow_nan=False, indent=1) + '\n'
    )
