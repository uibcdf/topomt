"""Replay the bounded junction decision on the registered controls."""

import argparse
import gzip
import json
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.boundary_alternatives import compare
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.corridor_core import localize, proposed_boundaries
from devtools.benchlab.corridor_core_study import _audit_fits, _point, _reference
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_decision import (
    choose_three,
    common_extent_groups,
    four_mouth_support,
    two_mouth_support,
)
from devtools.benchlab.junction_reference import LAB
from devtools.benchlab.section_partition_study import _checker
from devtools.benchlab.turning_routes_study import _frame
from devtools.reference_validator.model import record_digest

PROTOCOL = '235b4d148dbf4423a028a3e7407af47a0384bf19e1684ecd5bb78fc5d503f41e'
Y = 'branched_tube_y'
FORK = 'unequal_arm_junction'
PAIRS = 'paired_channel_junctions'
BLIND = 'channel_with_blind_side_arm'
RETURN = 'channel_with_rejoining_side_arm'

WALL = {
    'y235': (
        f'{Y}/corridor_core_235_v1.json.gz',
        '5b3edb482882c24286a6048ebc2cd9ac3f7b8e71fe93128166dc67ac77d222b0',
    ),
    'y240': (
        f'{Y}/corridor_core_240_v1.json.gz',
        '43b9f780439674e31f17e08125d21643a0e9b6945e08276171fb7db775f72a26',
    ),
    'dogleg': (
        f'{FORK}/corridor_core_dogleg_v1.json.gz',
        '5b1e8f3cdc8dcb053acc659ea6e6da78915be0b4a913c57b19eedd2c92dc4b09',
    ),
}
TURNS = {
    'y235': (
        f'{Y}/turning_routes_v1.json.gz',
        'ffbd2730392ba0ff9965578acdce5bfc74170f0c6e761f50dcbd5fa227d6aa15',
    ),
    'dogleg': (
        f'{FORK}/turning_routes_west_v1.json.gz',
        '111779fe08f436eed784c158b9378134959de13dd145d1cfbd0d827d007b8c77',
    ),
    'north_dogleg': (
        f'{FORK}/turning_routes_north_v1.json.gz',
        'd0403826a175640dceebcd80277e24dd5d505e99de4c96e73055d861a8817dae',
    ),
    'dogleg_larger': (
        f'{FORK}/turning_routes_west_larger_v1.json.gz',
        '580e3fdc08a899735e0e70230351a0bc76c224ee9e8b754068d772a1d1a71024',
    ),
    'bend': (
        'matched_lattice_bend/turning_routes_v1.json.gz',
        '9a3c6a6658cc256b1117f479f55292b8c3e8fa68018be3879048fa4af99b5d47',
    ),
}
OTHER = {
    'four': (
        f'{PAIRS}/corridor_observations_v1.json.gz',
        '9e492e5a6ee1d084f80b5f29f277c6a797758222b125af4bd0fa550dcb557cdf',
    ),
    'volumes': (
        f'{PAIRS}/physical_parts_v1.json.gz',
        '031aaf2f1b15e0fcacc51dead84594e1277122436ff8ac0fd34c3f3874868f63',
    ),
    'blind': (
        f'{BLIND}/blind_dfnd_v1.json.gz',
        '41aa0682f7dd49d3fe5f05485caa43c8b9c9ff9f266fe1aa45a2411658dd0c8b',
    ),
    'rejoined': (
        f'{RETURN}/rejoined_dfnd_v1.json.gz',
        '41db1edb6b9133ae2c69cc45cd1e7512cd8526beb87c59070c9ad28714fc5dea',
    ),
    'bypass': (
        f'{RETURN}/section_partition_v1.json.gz',
        'c659250f0247f95c26732ade0d33d0b90341e12efa29bef5f59c62034a703b62',
    ),
}
THREE = ('y235', 'y240', 'dogleg', 'north_dogleg', 'dogleg_larger')
CONTROLS = (
    'four_arm_crossing',
    'paired_channel_junctions',
    'blind',
    'rejoined',
    'bend',
)
SCHEMA = 'topomt.benchlab.junction-decision/1'


def _load(identity):
    name, digest = identity
    raw = (LAB / name).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'Changed evidence at {name}')
    return json.loads(gzip.decompress(raw))


def _turns(turning):
    return {
        f'{k}-{i}': dict(row, status='localized')
        for k, pool in turning.get('scales', {}).items()
        for i, row in enumerate(pool['centers'], 1)
    }


def _wall_partitions(topo, feature, model, proof, fits, origin):
    candidates = {}
    anchors = {'construction': origin}
    for key, row in fits.items():
        if row['status'] != 'localized':
            continue
        anchors[key] = _point(row['center_nm'])
        for offset in (1, 2):
            proposal = proposed_boundaries(model.probe, row, offset)
            if proposal is not None:
                candidates[f'{key}/{offset}r'] = proposal
    if not candidates:
        return {}
    return compare(
        topo, feature, model, candidates, anchors, measure=True, certificate=proof
    )


def _verify_identity(saved, model, query, capture, certificate):
    pred = saved['prediction']
    if (
        pred['model_sha256'] != model.digest
        or pred['result_key'] != query
        or saved['capture'] != capture
        or saved['certificate_sha256'] != certificate
    ):
        raise ValueError('The saved evidence belongs to another physical capture')


def _score_three(decision, report, localization):
    if decision['status'] == 'unresolved':
        return dict(status='unresolved')
    checks = {}
    for key, selected in decision['positions'].items():
        cut_checks = {}
        for label in selected['extent']['candidates']:
            candidate = report['candidates'][label]
            at = candidate['anchors'].get(key)
            cut_checks[label] = candidate['anchors']['construction'] == at
        checks[key] = dict(localization[key], contains_reference=cut_checks)
    return dict(
        status='passed'
        if all(
            row['meets_location_budget'] and any(row['contains_reference'].values())
            for row in checks.values()
        )
        else 'failed',
        positions=checks,
    )


def three(case, backend, proof):
    topo, model, source = _frame(case, backend)
    (parent,) = topo.get_features(by='type', value='channel')
    data = topo.dfnd
    capture, inventory = _state(topo), topo.to_records()
    query = data.dfn.parameters['result_key']
    certificate = record_digest(proof)
    turning = _load(TURNS[case])['results'] if case in TURNS else {}
    if turning:
        _verify_identity(turning, model, query, capture, certificate)
    old_wall = _load(WALL[case])['results'] if case in WALL else None
    if old_wall:
        _verify_identity(old_wall, model, query, capture, certificate)
        wall = old_wall['prediction']
    else:
        solver, mouths = _checker(model, data, proof)
        wall = json.loads(json.dumps(localize(model, data, parent, solver)))
    print(f'{case}: wall approaches {wall["status"]}', flush=True)
    origin, box, reference = _reference(case, model, proof, source)
    fits = wall.get('fits', {})
    wall_report = _wall_partitions(topo, parent, model, proof, fits, origin)
    turn_report = turning.get('partitions', {}).get('report', {})
    turn_predictions = _turns(turning.get('prediction', {}))
    decision = choose_three(fits, wall_report, turn_predictions, turn_report)
    frozen = record_digest(decision)
    if decision.get('method') == 'wall':
        if old_wall:
            scores = old_wall['localization']
        else:
            _, scores = _audit_fits(
                solver, {v: k for k, v in mouths.items()}, wall, origin, box
            )
        assessment = _score_three(decision, wall_report, scores)
    else:
        assessment = _score_three(
            decision, turn_report, turning.get('localization', {})
        )
    if _state(topo) != capture or topo.to_records() != inventory:
        raise ArithmeticError('The comparison changed the captured analysis')
    return dict(
        result_key=query,
        model_sha256=model.digest,
        certificate_sha256=certificate,
        capture=capture,
        wall_prediction=wall,
        wall_report=wall_report,
        decision=decision,
        decision_sha256=frozen,
        assessment=assessment,
        reference=reference,
        evidence={
            k: v[case] for k, v in (('wall', WALL), ('turn', TURNS)) if case in v
        },
    )


def _four_cases(backend):
    from devtools.benchlab.atomic_junction_reference import atomic_fixture
    from devtools.benchlab.unequal_junction import native

    recorded = _load(OTHER['four'])['cases']
    parts = _load(OTHER['volumes'])['cases']
    output = {}
    for case in ('four_arm_crossing', 'paired_channel_junctions'):
        source = recorded[case]
        model, _, _ = atomic_fixture(case)
        _, _, _, baseline = native(model, backend)
        if baseline != source['prediction']:
            raise ValueError(f'{case} graph differs from the frozen baseline')
        decision = four_mouth_support(baseline['inference'])
        physical = parts[case]
        if (
            baseline['query_key'] != physical['result_key']
            or model.digest != physical['model_sha256']
            or source['physical']['certificate'] != physical['physical_topology_sha256']
        ):
            raise ValueError(f'{case} spatial scores belong to a different capture')
        evaluations = {
            n: source['score']['candidates'][n] | physical['alternatives'][n]
            for n in decision['supports']
        }
        has_link = source['score']['connector_volume_A3'] is not None
        expected_links = [[0, 1]] if has_link else []
        status = 'unresolved'
        if evaluations:
            status = (
                'passed'
                if (
                    decision['selected']['internal_corridors'] == expected_links
                    and all(
                        row['contains_center'] and row['matched_reference'] is not None
                        for cut in evaluations.values()
                        for row in cut['individual']
                    )
                )
                else 'failed'
            )
        output[case] = dict(
            model_sha256=model.digest,
            result_key=baseline['query_key'],
            decision=decision,
            decision_sha256=record_digest(decision),
            assessment=dict(
                status=status,
                extent_status='unresolved_physical_boundary',
                candidates=evaluations,
                reference_connector_volume_A3=source['score']['connector_volume_A3'],
            ),
        )
    return output


def _two_cases(backend):
    from devtools.benchlab.side_arm_study import observe

    sections = _load(OTHER['bypass'])['results']
    output = {}
    for case in ('blind', 'rejoined'):
        saved = _load(OTHER[case])[case][backend]
        live = json.loads(json.dumps(observe(case, backend=backend)))
        for field in ('result_key', 'components', 'reference_sha256'):
            if live[field] != saved[field]:
                raise ValueError(f'{case} differs from the frozen {field}')
        (comp,) = [c for c in live['components'] if len(c['mouths']) == 2]
        section = sections[case]
        if section['result_key'] != live['result_key']:
            raise ValueError(f'{case} section belongs to a different capture')
        decision = two_mouth_support(comp['off_transit_pieces'], section['status'])
        frozen = record_digest(decision)
        groups = decision['attachment_groups']
        distal = set(live['anchors']['distal']['region_ids'])
        root = set(live['anchors']['left_root']['region_ids'])
        surviving = [r['opening_ids'] for r in section['remaining_components']]
        original = list(map(int, comp['mouths']))
        reference_count = section['reference']['surviving_components']
        if reference_count != len(surviving):
            raise ValueError(f'{case} section component count differs from its proof')
        if case == 'blind':
            correct = (
                decision['classification'] == 'single_attachment'
                and any(
                    distal <= set(g['region_ids'])
                    and root.intersection(g['transit_neighbors'])
                    for g in groups
                )
                and surviving == [[i] for i in original]
            )
        else:
            correct = (
                decision['classification'] == 'checked_bypass'
                and surviving == [original]
                and distal <= set(comp['simple_transit_region_ids'])
            )
        output[case] = dict(
            model_sha256=live['model_sha256'],
            result_key=live['result_key'],
            opening_ids=original,
            decision=decision,
            decision_sha256=frozen,
            assessment=dict(
                status='passed' if correct else 'failed',
                extent_status='unresolved_physical_boundary',
                cut_status=section['status'],
                surviving_opening_groups=surviving,
                distal_regions=sorted(distal),
                reference_root_regions=sorted(root),
            ),
        )
    saved_bend = _load(TURNS['bend'])['results']
    topo, model, _ = _frame('bend', backend)
    pred = saved_bend['prediction']
    query = topo.dfnd.dfn.parameters['result_key']
    _verify_identity(
        saved_bend, model, query, _state(topo), saved_bend['certificate_sha256']
    )
    decision = two_mouth_support([])
    correct = (
        len(pred['opening_ids']) == len(saved_bend['independent']['openings']) == 2
        and pred['status'] == 'requires_three_openings'
    )
    output['bend'] = dict(
        model_sha256=model.digest,
        result_key=query,
        opening_ids=pred['opening_ids'],
        decision=decision,
        decision_sha256=record_digest(decision),
        assessment=dict(
            status='passed' if correct else 'failed', extent_status='inapplicable'
        ),
    )
    return output


def _panel(directory):
    results = {}
    for case in (*THREE, 'controls'):
        path = directory / f'{case}.json.gz'
        record = json.loads(gzip.decompress(path.read_bytes()))
        expected = {case} if case != 'controls' else set(CONTROLS)
        if (
            record['protocol_sha256'] != PROTOCOL
            or record['schema'] != SCHEMA
            or set(record['results']) != expected
            or any(
                record_digest(row['decision']) != row['decision_sha256']
                for row in record['results'].values()
            )
        ):
            raise ValueError(f'Changed replay evidence at {path}')
        if case != 'controls':
            row = record['results'][case]
            decision = row['decision']
            if decision['status'] == 'supported':
                if decision['method'] == 'wall':
                    report = row['wall_report']
                else:
                    report = _load(TURNS[case])['results']['partitions']['report']
                row['common_extent_groups'] = {
                    name: common_extent_groups(v['extent'], report)
                    for name, v in decision['positions'].items()
                }
        results.update(record['results'])
    return results


def main():
    """Write a verified three-mouth replay or the combined control panel."""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case', choices=(*THREE, 'controls', 'panel'))
    ap.add_argument('output', type=Path)
    ap.add_argument('--backend', choices=('python', 'rust'), default='python')
    ap.add_argument('--certificate', type=Path)
    ap.add_argument('--replays', type=Path)
    args = ap.parse_args()
    protocol = LAB / Y / 'junction_decision_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed junction decision protocol')
    if args.case == 'panel' and args.replays is not None:
        results = _panel(args.replays)
    elif args.case == 'panel':
        ap.error('The panel requires its six replay files')
    elif args.case == 'controls':
        results = _four_cases(args.backend) | _two_cases(args.backend)
    elif args.certificate is not None:
        proof = json.loads(args.certificate.read_bytes())
        results = {args.case: three(args.case, args.backend, proof)}
    else:
        ap.error('The case requires its verified full-hull certificate')
    _write(
        args.output,
        dict(
            schema=SCHEMA,
            protocol_sha256=PROTOCOL,
            results=results,
            evidence=(OTHER | {'bend': TURNS['bend']})
            if args.case in ('controls', 'panel')
            else {},
        ),
    )


if __name__ == '__main__':
    main()
