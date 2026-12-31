from fractions import Fraction as F

import pytest

from devtools.benchlab import inferred_course_extent as inference
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.inferred_course_extent import (
    REFERENCE_CASE,
    read_qualified_panel,
    stable_spans,
)

RIGHT_ANGLE = 'f0fce1262aec2539c8def84da7bb503df6786b9f5ced8bca92ec825fc26a2d22'
OBLIQUE = 'd0b1a67d87f71bce7d504c47c40b331ad0d0b7246213aa40fa602a708bff51a0'
TRANSITION = '772c15e353821997c4563fb021df30297abca9177d4cd05b7f240aab8a8ce9f4'
READBACK = '880cc66d7e710b9c7568380cd540bb84accd80c8a038d752d6b313476533845a'


def _row(shape='cleft_candidate', direction=('1', '0', '0'), status='measured'):
    return dict(
        start_nm=['0', '0', '1'],
        stop_nm=['1', '0', '1'],
        depth_nm=['2', '3'],
        width_nm=['1/2', '1'],
        length_nm=['1', '1'],
        shape=shape,
        direction=list(direction),
        status=status,
    )


def _samples(*rows):
    return {str(scale): {'spans': [row]} for scale, row in zip((1, 2, 4), rows)}


def test_agreed_direction_and_shape_keep_the_widest_supported_bounds():
    a = _row()
    b = dict(_row(direction=('4', '1', '0')), width_nm=['1/3', '3/2'])
    (result,) = stable_spans(_samples(a, b, a))
    assert result['shape'] == 'cleft_candidate'
    assert result['width_nm'] == ['1/3', '3/2']


def test_direction_disagreement_and_single_scale_abstention_are_preserved():
    a = _row()
    (turn,) = stable_spans(_samples(a, a, _row(direction=('1', '1', '0'))))
    assert turn['shape'] == 'unresolved'
    assert turn['reason'] == 'secant_direction_disagreement'
    (unknown,) = stable_spans(_samples(a, _row('unresolved'), a))
    assert unknown['shape'] == 'unresolved'
    assert unknown['reason'] == 'shape_intervals_overlap'


@pytest.mark.parametrize(
    'case,digest', [('right_angle', RIGHT_ANGLE), ('oblique', OBLIQUE)]
)
def test_inference_recovers_both_middle_cores_in_both_layouts(case, digest):
    data = _read(REFERENCE_CASE / f'inferred_{case}_v1.json.gz', digest)
    assert [r['shape'] for r in data['runs']] == ['cleft_candidate', 'groove_candidate']
    assert data['volume']['status'] == 'passed'
    layouts = data['volume']['layouts']
    for row in layouts.values():
        assert row['turn_unassigned']
        assert row['narrow_end_in_groove']['fraction'] == '0'
        assert {
            k: v['middle_half']['fraction'] for k, v in row['core_checks'].items()
        } == {
            'cleft': '1',
            'groove': '1',
        }
        assert F(row['volumes_nm3']['unassigned'][0]) > 0
    for name, interval in layouts['coarse']['volumes_nm3'].items():
        lo, hi = map(F, interval)
        a, b = map(F, layouts['refined']['volumes_nm3'][name])
        assert max(lo, a) <= min(hi, b)


def test_transition_abstains_and_cannot_substitute_for_the_oblique_gate():
    transition = _read(REFERENCE_CASE / 'inferred_transition_v1.json.gz', TRANSITION)
    right = _read(REFERENCE_CASE / 'inferred_right_angle_v1.json.gz', RIGHT_ANGLE)
    assert transition['comparison']['status'] == 'abstained'
    assert transition['comparison']['reference']['trial_shape'] == 'unresolved'
    assert not transition['runs']
    assert not any(
        row['qualified'] for row in transition['comparison']['measured_runs']
    )
    with pytest.raises(ValueError, match='two bend'):
        read_qualified_panel({'right_angle': right, 'transition': transition})


def test_readback_keeps_inferred_volumes_and_uncertainty_on_the_original_pocket(
    monkeypatch,
):
    panel = _read(REFERENCE_CASE / 'inferred_readback_v1.json.gz', READBACK)['readback']
    assert set(panel) == {'right_angle', 'oblique'}
    evidence = {
        'transition': _read(
            REFERENCE_CASE / 'inferred_transition_v1.json.gz', TRANSITION
        )
    }
    for name, digest in (('right_angle', RIGHT_ANGLE), ('oblique', OBLIQUE)):
        record = panel[name]
        evidence[name] = _read(REFERENCE_CASE / f'inferred_{name}_v1.json.gz', digest)
        volume = evidence[name]['volume']
        original = volume['layouts']['coarse']['volumes_nm3']
        assert record['parent_type'] == 'pocket'
        assert record['parent_support']['kind'] == 'probe_center_region'
        assert record['mouth_support']['kind'] == 'probe_center_opening'
        assert record['roundtrip_preserved'] and record['rename_preserved']
        cleft, groove, outside = record['observations']
        assert cleft['shape'] == 'cleft_candidate'
        assert groove['shape'] == 'groove_candidate'
        assert cleft['attributed_volume_nm3'] == original['cleft']
        assert groove['attributed_volume_nm3'] == original['groove']
        assert outside['state'] == 'unresolved' and outside['shape'] is None
        assert outside['unassigned_parent_volume_nm3'] == original['unassigned']
    monkeypatch.setattr(inference, '_readback', lambda row: panel[row['case']])
    assert read_qualified_panel(evidence)['readback'] == panel
