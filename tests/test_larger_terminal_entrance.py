"""Control the interior size without moving the throat or losing the old anchor."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import terminal_recess as replay
from devtools.benchlab.trench_recess import PROBES, fixture

CASE = 'larger_terminal'


def test_live_capture_distinguishes_contact_from_confinement():
    row = replay.observe(PROBES[2], 'python', case=CASE)
    for name in ('recess', 'old_center'):
        assert row['positions'][name]['access'] == 'enclosed'
        assert row['positions'][name]['feature_id'] == 'VOI-1'
    assert row['positions']['neck']['feature_id'] is None
    assert row['positions']['neck']['fit'] == 'contact'
    assert row['slices']['neck']['status'] == 'unavailable'
    assert row['stations']['terminal']['recess']['fit'] == 'contact'
    assert row['stations'][CASE]['recess']['fit'] == 'free'
    assert row['state']['dry_cells']


@pytest.mark.parametrize('probe', PROBES)
def test_station_fit_and_communication_are_separate(probe):
    row = replay.receipt(probe, case=CASE)
    baseline = replay.receipt(probe)
    small, big = [row['stations'][k] for k in ('terminal', CASE)]
    assert row['families'] == baseline['families']
    assert small['old_center']['fit_limit_nm'] == big['old_center']['fit_limit_nm']
    for rec, limit in [(small, F(1, 8)), (big, F(3, 8))]:
        lo, hi = map(F, rec['recess']['fit_limit_nm'])
        assert lo <= limit <= hi
    open_neck = probe < F(1, 8)
    assert big['recess']['access'] == ('open' if open_neck else 'enclosed')
    assert small['recess']['access'] == ('open' if open_neck else 'excluded')
    assert small['old_center']['access'] == big['recess']['access']
    for name, route in row['routes'].items():
        assert route['status'] == baseline['routes'][name]['status']
        if name != 'approach' or open_neck:
            assert route['capacity_nm'] == baseline['routes'][name]['capacity_nm']
    if open_neck:
        saved = replay.receipt(probe, case='lateral')['approaches']['terminal']
        for k, route in row['straight_and_turning'].items():
            assert route['status'] == saved[k]['status'] == 'measured'
            assert route['capacity_nm'] == saved[k]['capacity_nm']
            assert route['points_nm'] == saved[k]['points_nm']
    else:
        assert 'straight_and_turning' not in row


def _parts(row, name):
    section = row['slices'][name]
    if 'parts' in section:
        return [section['parts'][side] for side in ('course', 'recess')]
    return sorted(row['parents'].values(), key=lambda p: not p['opening_ids'])


def _overlaps(a, b):
    return max(F(a[0]), F(b[0])) <= min(F(a[1]), F(b[1]))


@pytest.mark.parametrize('probe', PROBES)
def test_compare_both_sides_before_and_after_closure(probe):
    row = replay.receipt(probe, case=CASE)
    old = replay.receipt(probe)
    a_model = fixture('terminal', probe)
    b_model = fixture(CASE, probe)
    for name, cut in row['slices'].items():
        small_front, small_room = _parts(old, name)
        front, room = _parts(row, name)
        if 'parts' in cut:
            assert cut['status'] == 'separating'
            assert _overlaps(cut['area_nm2'], old['slices'][name]['area_nm2'])
        else:
            assert name == 'neck' and cut['status'] == 'unavailable'
        assert len(front['opening_ids']) == 1
        assert not room['opening_ids']
        assert _overlaps(front['volume_nm3'], small_front['volume_nm3'])
        assert F(small_room['volume_nm3'][1]) < F(room['volume_nm3'][0])
        assert F(room['volume_nm3'][1]) < F(front['volume_nm3'][0])

        def area(part, index):
            return sum(F(pair[index]) for pair in part['walls_nm2'].values())

        # The recess gains wall and volume at each cut, but still has
        # less of each than the exposed course. Compare outward bounds.
        assert area(small_room, 1) < area(room, 0)
        assert area(room, 1) < area(front, 0)
        assert area(room, 0) * F(front['volume_nm3'][0]) > area(front, 1) * F(
            room['volume_nm3'][1]
        )
        a = {
            a_model.atoms[int(i)].center: area
            for i, area in small_front['walls_nm2'].items()
        }
        b = {
            b_model.atoms[int(i)].center: area for i, area in front['walls_nm2'].items()
        }
        assert a.keys() == b.keys() and len(b) == 61
        assert all(_overlaps(a[p], b[p]) for p in a)
        assert len(room['walls_nm2']) == 54
        assert front['walls_nm2'].keys() & room['walls_nm2'].keys() == {
            '166',
            '170',
            '171',
            '175',
        }
