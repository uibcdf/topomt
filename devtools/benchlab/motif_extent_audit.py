"""Measure shared and disputed support across physically admissible motif cuts."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab import junction_corridor as corridor
from devtools.benchlab import throat_volumes as throat
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree, regional_volumes
from devtools.reference_validator.verify._interval import _Interval, _outward

TUBE = '117ab97250e591b974397cc1aceec56a99e8c099f5fc44f9985023dc687d9b14'
JUNCTIONS = '9e492e5a6ee1d084f80b5f29f277c6a797758222b125af4bd0fa550dcb557cdf'


def _record(ids, weights):
    total = _outward(_sum(weights[i] for i in ids), 128)
    return dict(
        regions=sorted(ids), volume_nm3=[str(max(0, total.lower)), str(total.upper)]
    )


def consensus(weights: dict, assignments: list[dict[str, str]]) -> dict:
    """Separate stable assignments, disagreement and wholly unassigned volume."""
    weights = {str(i): volume for i, volume in weights.items()}
    if not assignments or any(not row.keys() <= weights.keys() for row in assignments):
        raise ValueError('Every alternative must refer to the same captured support')
    groups = defaultdict(list)
    for rid in weights:
        roles = tuple(sorted({a.get(rid, 'unassigned') for a in assignments}))
        groups[roles].append(rid)
    absent = groups.pop(('unassigned',), [])
    return dict(
        certain={
            roles[0]: _record(ids, weights)
            for roles, ids in groups.items()
            if len(roles) == 1
        },
        disputed=[
            dict(roles=list(roles), **_record(ids, weights))
            for roles, ids in sorted(groups.items())
            if len(roles) > 1
        ],
        unassigned=_record(absent, weights),
    )


def tube() -> dict:
    """Audit the physically admissible archived tube cuts on both meshes."""
    frozen = _read(throat.CASE / 'throat_volumes_v1.json.gz', TUBE)
    results = {}
    for name, case in frozen['cases'].items():
        meshes = {}
        for mesh, records in case['meshes'].items():
            states = {}
            for state, row in records['states'].items():
                weights = {
                    i: _Interval(*map(F, pair))
                    for i, pair in row['nodes_nm3']['whole'].items()
                }
                alternatives = []
                errors = []
                for candidate in row['selections']:
                    if not all(candidate['connected'].values()):
                        continue
                    left = {str(i) for i in candidate['left']}
                    groups = {'left': left, 'right': set(weights) - left}
                    throat.check_terminals(
                        groups,
                        {
                            k: {str(i) for i in ids}
                            for k, ids in row['terminals'].items()
                        },
                    )
                    alternatives.append(
                        {i: side for side, ids in groups.items() for i in ids}
                    )
                    errors.append(
                        {
                            k: candidate[k]
                            for k in ('missed', 'excess', 'symmetric_difference')
                        }
                    )
                result = consensus(weights, alternatives)
                result['errors_nm3'] = errors
                result['terminal_ids'] = row['terminals']
                result['node_key'] = row['key']
                for entry in result['disputed']:
                    entry['reference_sides_nm3'] = {
                        side: _record(
                            entry['regions'],
                            {
                                i: _Interval(*map(F, pair))
                                for i, pair in row['nodes_nm3'][side].items()
                            },
                        )['volume_nm3']
                        for side in ('left', 'right')
                    }
                states[state] = result
            meshes[mesh] = states
        results[name] = meshes
    return results


def _junction_assignment(cut, score):
    roles = {}
    for ids, row in zip(cut['zones'], score['individual'], strict=True):
        for rid in ids:
            roles[str(rid)] = f'junction:{row["matched_reference"]}'
    for remainder in cut['residual']:
        mouths, zones = remainder['mouths'], remainder['zones']
        if len(mouths) == 1 and len(zones) == 1:
            role = f'arm:{mouths[0]}'
        elif not mouths and len(zones) == 2:
            role = 'connector'
        else:
            continue
        for rid in remainder['regions']:
            if str(rid) in roles:
                raise ValueError('A junction cut assigns the same node twice')
            roles[str(rid)] = role
    return roles


def junction(case: str, *, backend: Literal['python', 'rust']) -> dict:
    """Compare admissible fork or crossing assignments on the same exact graph."""
    archived = _read(corridor.CASE / 'corridor_observations_v1.json.gz', JUNCTIONS)[
        'cases'
    ][case]
    model, cfg, _ = corridor.atomic_fixture(case)
    _, graph, _, baseline = corridor.junction.native(model, backend)
    if baseline != archived['prediction']:
        raise ValueError(
            'Current junction inference differs from the archived prediction'
        )
    total, values = regional_volumes(model, graph)
    weights = {str(i): v for i, v in values.items()}
    scores = archived['score']['candidates']
    pred = baseline['inference']
    cuts = {f'width_{r["extra_hops"]}': r for r in pred['widths'] if r['valid']} | pred[
        'thinned'
    ]
    target_count = len(cfg['expected_terminal_groups'])
    target_degrees = sorted(
        len(group) + (target_count == 2) for group in cfg['expected_terminal_groups']
    )
    accepted, rejected = {}, {}
    alternatives = []
    for name, cut in cuts.items():
        score = scores[name]
        bridge = sum(not r['mouths'] and len(r['zones']) == 2 for r in cut['residual'])
        matched = {r['matched_reference'] for r in score['individual']}
        if (
            matched != set(range(target_count))
            or bridge != target_count - 1
            or sorted(cut['degrees']) != target_degrees
        ):
            rejected[name] = dict(degrees=cut['degrees'], connector_count=bridge)
            continue
        roles = _junction_assignment(cut, score)
        alternatives.append(roles)
        accepted[name] = dict(
            degrees=cut['degrees'],
            terminal_arms=cut['terminal_arms'],
            junction_errors=score['individual'],
            connector_errors=score['connector'],
        )
    if not agree(total, _sum(weights.values())):
        raise ArithmeticError('Region volumes do not reproduce the full wet support')
    return dict(
        accepted=accepted,
        rejected=rejected,
        agreement=consensus(weights, alternatives),
        total_nm3=_record(weights, weights)['volume_nm3'],
        graph_key=baseline['query_key'],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    _write(
        args.output,
        dict(
            tube=tube(),
            junctions={
                name: junction(name, backend=args.backend) for name in corridor.CASES
            },
        ),
    )
