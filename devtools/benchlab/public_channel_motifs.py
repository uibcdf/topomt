"""Replay automatic public channel motifs against frozen, checked BenchLab results."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.atomic_junction_reference import atomic_fixture
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_decision_study import THREE, _frame, _load
from devtools.benchlab.public_junction_evaluation import captured_proposal
from devtools.benchlab.section_partition_study import _capture
from devtools.benchlab.side_arm_reference import fixture
from topomt import pyunitwizard as puw

LINKED = {
    'four_arm_crossing': 'a2ab6e5f1e4b71cb734ce1db940dd5779c5e337cfcb827cbf71ec0352063161b',
    'paired_channel_junctions': 'd6fcebbfc8b915037064cb5bc515890d049c370ee5f8d468e73d7427c6e70608',
}
BLIND = 'channel_with_blind_side_arm'
RETURN = 'channel_with_rejoining_side_arm'
SIDE = {
    'blind': (
        f'{BLIND}/inferred_roots_v1.json.gz',
        '7908848439b52cb26c15fc0f401da21407188aec7eee30775c5915769f2bc0ca',
    ),
    'rejoined': (
        f'{RETURN}/inferred_roots_v1.json.gz',
        'a14d69a5fae9520a7926f2fdc1777901f5dc1f89a953b43875176656ac0feb2e',
    ),
    'rejoined_left_blocked': (
        f'{RETURN}/inferred_roots_left_closed_v1.json.gz',
        '759b242c61da161968a13b1950f96eff785fb0286ef0f8213f5c03abd90d2bfc',
    ),
    'blind_left_blocked': (
        f'{BLIND}/inferred_roots_closed_v1.json.gz',
        '548560db914a1c67f5299c28c5bce91d6b67bba84e23709d580b7840ba60383e',
    ),
    'bend': (
        'matched_lattice_bend/inferred_side_roots_v1.json.gz',
        '262eab4c57d0efdd85532eb5099f8a5def5e2d182ce399b0cc7facad21204c59',
    ),
}


def _volume(actual, expected):
    lo, hi = (F(puw.get_value(v, to_unit='nm**3')) for v in actual)
    low, high = map(F, expected)
    if max(lo, low) > min(hi, high):
        raise ArithmeticError('Public volume does not overlap the verified interval')
    return list(map(str, (lo, hi)))


def _three(result, case):
    center, alternatives, saved, extent = captured_proposal(case)
    strategy = 'wall' if saved['decision']['method'] == 'wall' else 'turning_routes'
    if (
        result['status'] != 'supported'
        or result['strategy'] != strategy
        or result['result_key'] != saved['result_key']
    ):
        raise ArithmeticError(f'{case} did not recover the declared junction strategy')
    (motif,) = result['motifs']
    accepted = {
        k for k, row in motif['alternatives'].items() if row['status'] == 'admitted'
    }
    if (
        motif['center_nm'] != list(map(str, puw.get_value(center, to_unit='nm')))
        or len(motif['common_extent_groups']) != 1
        or len(motif['extents']) != len(extent['extents'])
        or set(result['openings']) != set(extent['opening_ids'])
        or accepted != alternatives.keys()
    ):
        raise ArithmeticError(f'{case} differs in center, extent or opening support')
    volumes = {
        k: _volume(v, extent['volumes'][k])
        for k, v in motif['volume_intervals'].items()
    }
    return dict(
        center_nm=motif['center_nm'], extents=len(motif['extents']), volumes_nm3=volumes
    )


def _linked(result, saved):
    if result['status'] != 'supported':
        raise ArithmeticError('The connected role assignment remains unresolved')
    evidence = result['evidence']
    name = evidence['selected_alternative']
    expected_decisions = saved['assessment']['candidates']
    band = saved['prediction']['band']
    actual = evidence['alternatives']
    if (
        name != saved['assessment']['first_admitted_offset_r'] + 'r'
        or evidence['degrees'] != band['degrees']
        or evidence['terminal_arms'] != band['terminal_arms']
        or {k: v['status'] for k, v in actual.items()}
        != {k: v['status'] for k, v in expected_decisions.items()}
    ):
        raise ArithmeticError('The public role or section assignments differ')
    expected = expected_decisions[name]
    volumes = {
        k: _volume(v, expected['volume_nm3'][k])
        for k, v in actual[name]['volume_intervals'].items()
    }
    return dict(degrees=evidence['degrees'], selected=name, role_volumes_nm3=volumes)


def _side(result, topo, saved):
    expected = saved['decision']['selected']
    if not expected:
        if result['status'] != 'unresolved' or result['motifs']:
            raise ArithmeticError('A negative side-arm control produced a motif')
        if saved['assessment'].get('separate_void') and (
            result['reason'] != 'no_side_excursion'
            or len(topo.get_features(by='type', value='void')) != 1
        ):
            raise ArithmeticError('The detached Void or sealed arm has changed')
        return dict(reason=result['reason'])
    if (
        result['status'] != 'supported'
        or result['evidence']['selected_alternatives'] != expected
    ):
        raise ArithmeticError(
            'The public side-arm cuts differ from the checked selection'
        )
    answers = {}
    for motif in result['motifs']:
        label = motif['proposal']
        original = saved['assessment']['selections'][label]
        roots = sorted(tuple(map(F, row['root_nm'])) for row in motif['roots'])
        if roots != sorted(
            tuple(map(F, row['predicted_nm'])) for row in original['roots']
        ):
            raise ArithmeticError('The public side-arm root coordinates differ')
        answers[label] = dict(
            kind=motif['kind'],
            roots_nm=[list(map(str, root)) for root in roots],
            volume_nm3=_volume(motif['volume_interval'], original['branch_volume_nm3']),
        )
    return answers


def replay(case, backend):
    """Check one of the twelve registered geometries using only its captured input."""
    if case in THREE or case == 'bend':
        topo, _, _ = _frame(case, backend)
    else:
        model, _, _ = (atomic_fixture if case in LINKED else fixture)(case)
        topo, _, _ = _capture(model, backend)
    (parent,) = topo.get_features(by='type', value='channel')
    graph, records = _state(topo), topo.to_records()
    report = topo.get_feature_channel_motifs(parent.feature_id, include_volumes=True)
    if graph != _state(topo) or records != topo.to_records():
        raise ArithmeticError(f'{case} changed the original DFN or registry')
    if case in THREE:
        checked = _three(report, case)
    elif case in LINKED:
        saved = _load((f'{case}/inferred_boundaries_v1.json.gz', LINKED[case]))[
            'results'
        ]
        if report['result_key'] != saved['result_key']:
            raise ArithmeticError(f'{case} differs from the checked capture')
        checked = _linked(report, saved)
    else:
        saved = _load(SIDE[case])['results']
        if report['result_key'] != saved['result_key']:
            raise ArithmeticError(f'{case} differs from the checked capture')
        checked = _side(report, topo, saved)
    return dict(
        result_key=report['result_key'],
        mesh_key=report['mesh_key'],
        status=report['status'],
        strategy=report['strategy'],
        opening_ids=sorted(report['openings']),
        result=checked,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*THREE, *LINKED, *SIDE))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    result = replay(args.case, args.backend)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.public-channel-motifs/1',
            case=args.case,
            report=result,
        ),
    )


if __name__ == '__main__':
    main()
