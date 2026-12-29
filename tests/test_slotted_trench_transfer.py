"""Test escape and local shape without using catalogue names to infer either."""

from copy import deepcopy
from fractions import Fraction as F

import pytest

from devtools.benchlab import slotted_trench as replay
from devtools.benchlab import slotted_trench_reference as ref
from devtools.benchlab.terminal_recess import _pair
from devtools.benchlab.well_collar import _overlap


def test_one_blocked_direction_does_not_imply_trapping():
    reference = ref.read('slot')[1]
    row = replay.observe('slot', reference, 'python')
    assert row['station']['access'] == 'open'
    assert row['routes']['direct']['status'] == 'unavailable'
    assert (
        len({r['opening'] for r in row['routes'].values() if r['status'] == 'measured'})
        == 6
    )
    assert row['automatic']['status'] == 'multiple_openings'


@pytest.mark.parametrize('case', ref.LEVELS)
def test_fixed_sites_access_and_public_owner_follow_the_same_geometry(case):
    rows = replay.read(case)
    for row, expected in zip(rows, ref.read(case), strict=True):
        full = expected['full']
        assert row['station']['fit'] == 'free'
        assert row['station']['access'] == ('open' if full['openings'] else 'enclosed')
        assert len(row['openings']) == full['openings']
        assert row['witnesses']['reference_regions'] == 1
        assert row['witnesses']['reference_openings'] == full['openings']
        assert row['witnesses']['checked_node_witnesses'] > 0
        assert row['state']['wet_key'] and row['state']['dry_key']
        assert _overlap(_pair(row['volume_nm3']), full['volume_nm3'])
        for name, path in row['routes'].items():
            route = expected['routes'][name]
            assert (path['status'] == 'measured') == route['clear']
            if route['clear']:
                assert (
                    row['openings'][str(path['opening'])]['reference']
                    == full['locations'][name]['opening']
                )
                assert _overlap(_pair(path['capacity_nm']), route['capacity_nm'])
            else:
                assert path['opening'] is None and path['reason'] == 'blocked_route'


def test_morphology_is_scoped_to_the_measured_course():
    shallow, deep, boundary, slot = [replay.read(k) for k in ref.LEVELS]
    for row in shallow:
        assert row['provided']['summary'] == 'groove_candidate'
    for row in deep:
        assert row['provided']['summary'] == 'cleft_candidate'
    assert boundary[0]['provided']['summary'] == 'unresolved'
    assert [row['station']['access'] for row in slot] == ['open', 'open', 'enclosed']
    assert [len(row['openings']) for row in slot] == [1, 6, 0]
    assert slot[-1]['automatic']['status'] == 'enclosed'
    assert slot[-1]['provided']['status'] == 'blocked_vertical'
    assert all(row['station']['access'] == 'open' for row in deep)


def test_reject_a_crossed_assignment_between_the_six_exits():
    row = deepcopy(replay.read('slot')[1])
    routes = row['routes']
    routes['offset_1']['opening'] = routes['offset_-1']['opening']
    with pytest.raises(ArithmeticError, match='opening'):
        replay.check_paths(row, ref.read('slot')[1])


@pytest.mark.parametrize('case', ref.LEVELS)
def test_local_summary_keeps_gaps_in_the_original_course(case):
    for row in replay.read(case):
        for name in ['provided', 'automatic']:
            measured = row[name]
            if measured['status'] != 'measured':
                assert 'summary' not in measured
                continue
            length = F(measured['course_lower_nm'])
            runs = measured['runs']
            assert sum(F(s['length_nm'][0]) for s in measured['spans']) == length
            assert (
                F(measured['supported_lower_nm'])
                == sum(F(r['length_lower_nm']) for r in runs)
                <= length
            )
            if measured['summary'] in ('groove_candidate', 'cleft_candidate'):
                assert len(runs) == 1
                assert F(runs[0]['length_lower_nm']) == length
                assert all(s['shape'] == measured['summary'] for s in measured['spans'])
        if case == 'shallow':
            assert row['automatic']['summary'] == 'unresolved'
        if case == 'deep':
            assert row['automatic']['summary'] == 'cleft_candidate'


def test_one_interior_changes_family_with_the_physical_openings():
    rows = replay.read('slot')
    for row, kind in zip(rows, ('pocket', 'channel', 'void'), strict=True):
        fid = row['station']['feature_id']
        assert row['families'][fid] == kind
        assert {key for key, val in row['families'].items() if val == 'mouth'} == {
            item['mouth'] for item in row['openings'].values()
        }
    assert len({row['state']['result_key'] for row in rows}) == 3
    assert rows[0]['automatic']['summary'] == 'cleft_candidate'
    assert rows[0]['provided']['summary'] == 'cleft_candidate'
    assert rows[1]['automatic']['status'] == 'multiple_openings'
    assert rows[2]['station']['access'] == 'enclosed'


def test_shallow_transverse_step_sets_the_largest_width_upper_bound():
    # Diagnostic of these specific paths. Preserve both unresolved ends.
    for i, row in enumerate(replay.read('shallow')):
        automatic = row['automatic']
        first, *middle, last = automatic['spans']
        assert first['shape'] == last['shape'] == 'unresolved'
        assert {s['shape'] for s in middle} == {'groove_candidate'}
        (crossing,) = [s for s in middle if s['start_nm'][0] == s['stop_nm'][0]]
        assert crossing['start_nm'][1] != crossing['stop_nm'][1]
        width = F(crossing['width_nm'][1])
        other = max(F(s['width_nm'][1]) for s in middle if s is not crossing)
        length = sum(F(s['length_nm'][0]) for s in middle)
        assert other < min(width, length)
        assert (length > width) == bool(automatic['runs']) == (i == 1)


def test_the_greatest_route_capacity_matches_the_last_open_window():
    for row in replay.read('slot')[:2]:
        for k, route in row['routes'].items():
            if k == 'direct':
                continue
            lo, hi = _pair(route['capacity_nm'])
            assert (8 * lo / ref.H + 4) ** 2 <= 73 <= (8 * hi / ref.H + 4) ** 2
