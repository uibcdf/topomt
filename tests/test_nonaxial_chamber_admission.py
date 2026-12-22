"""Reject a chamber boundary when the same mouths fit different extents."""

from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import nonaxial_chamber_admission as study
from devtools.benchlab import nonaxial_window_profile as profile
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box
from devtools.reference_validator.model import Box

RECEIPTS = {
    'near_elbow': '1be4e5bbd914cc2e2d0a8398dd85daa4a14253564baac4ed2455375392498988',
    'stepped_outlet': '66ac99e318c4408a872b0a1d102801f9140740bb728568523fcdb5e2ab267fe1',
    'stepped_wall': 'cad03cec5fa2515e740f51affe768d5150591c08a78d841690e1827ec7b865f2',
}


def test_admission_needs_one_distinct_original_mouth_across_each_portal():
    center = dict(part_ids=[0], opening_ids=[], boundary_portal_ids=[0, 1, 2, 3])
    report = dict(
        status='separating',
        remaining_components=[
            center,
            *[dict(part_ids=[i], opening_ids=[i]) for i in range(1, 5)],
        ],
        portals={i: dict(part_ids=[0, i + 1], plane_id=i) for i in range(4)},
    )
    mouths = {i: i + 1 for i in range(4)}
    assert study.central_piece(report, mouths) == center
    assert study.central_piece(report, mouths | {0: 2, 1: 1}) is None
    assert study.central_piece(report | {'status': 'bypass'}, mouths) is None


def test_two_valid_cuts_with_positive_difference_remain_ambiguous():
    volumes = [(F(11, 10), F(12, 10)), (F(16, 10), F(17, 10))]
    result = study.extent_envelope(volumes)
    assert result['status'] == 'ambiguous_boundary'
    assert result['common_volume_nm3'] == ['11/10', '6/5']
    assert result['possible_volume_nm3'] == ['8/5', '17/10']
    assert result['variable_volume_nm3'] == ['2/5', '3/5']
    assert study.extent_envelope(volumes[:1])['status'] == 'one_sampled_boundary'
    assert study.extent_envelope([])['status'] == 'no_supported_boundary'


def test_distal_change_preserves_the_box_but_the_local_edit_can_reach_it():
    near, _, _, box = study._inputs('near_elbow')
    step, *_ = study._inputs('stepped_outlet')
    wall, *_ = study._inputs('stepped_wall')
    largest = Box(box.lower, (F(5, 16), *box.upper[1:]))
    distal = changed_balls_clear_box(near, step, largest)
    assert distal['certified'] and F(distal['min_distance_squared_nm2']) == F(25, 256)
    assert not changed_balls_clear_box(step, wall, largest)['certified']


def test_frozen_profile_rejects_the_sampled_sustained_narrowing_selector():
    folder = study.elbow.CASE
    saved = _read(
        folder / 'nonaxial_window_profile_v1.json.gz',
        '085bba804ce978f5e87a5031ebef86b70742f5b24c25642f4128ef2bac3d0ee5',
    )
    assert (
        sha256((folder / 'nonaxial_profile_protocol.md').read_bytes()).hexdigest()
        == saved['protocol_sha256']
        == profile.PROTOCOL
    )
    assert set(saved['cases']) == set(RECEIPTS)
    for case, result in saved['cases'].items():
        model, *_ = study._inputs(case)
        assert result['source_sha256'] == model.digest
        assert F(result['reference_window_nm']) - F(result['selected_nm']) == F(1, 16)
        assert result['minimum_area_nm'] == result['earliest_closure_nm'] == ['1/4']


@pytest.mark.parametrize('case', RECEIPTS)
def test_frozen_cuts_preserve_the_four_mouths_and_a_positive_volume_difference(case):
    archive = study.elbow.CASE / f'nonaxial_{case}_v1.json.gz'
    record = _read(archive, RECEIPTS[case])
    model, *_ = study._inputs(case)
    assert record['model_sha256'] == model.digest
    assert record['protocol_sha256'] == study.PROTOCOL
    if case == 'stepped_wall':
        assert record['wall_protocol_sha256'] == study.WALL_PROTOCOL
    assert record['backends'] == ['python', 'rust']
    assert not record['chord_free']
    assert record['envelope']['status'] == 'ambiguous_boundary'
    assert F(record['envelope']['variable_volume_nm3'][0]) > 0
    assert [r['east_plane_nm'] for r in record['candidates']] == ['3/16', '1/4', '5/16']
    mouth_ids = set(record['capture']['mouths'].values())
    for row in record['candidates']:
        assert row['checked_topology']['surviving_components'] == 5
        assert row['checked_topology']['blocked'] == 4
        assert sorted(len(ids) for ids in row['part_openings']) == [0, 1, 1, 1, 1]
        assert {i for ids in row['part_openings'] for i in ids} == mouth_ids
        a, b = map(F, row['native_volume_nm3'])
        lo, hi = map(F, row['reference_volume_nm3'])
        assert max(a, lo) <= min(b, hi)
        assert max(b - a, hi - lo) <= F(1, 10**9)
