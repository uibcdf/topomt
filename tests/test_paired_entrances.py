"""Read two peer candidates through one shared opening without duplicating space."""

from copy import deepcopy
from fractions import Fraction as F

import pytest

from devtools.benchlab import paired_recess as twin
from devtools.benchlab import paired_recess_reference as pair
from devtools.benchlab import terminal_recess as replay
from devtools.benchlab.trench_recess import PROBES, fixture


def test_live_contact_produces_two_different_voids():
    row = twin.observe(PROBES[2], 'python')
    assert sorted(row['families'].values()) == ['mouth', 'pocket', 'void', 'void']
    positions = row['positions']
    assert all(positions[s + '_neck']['fit'] == 'contact' for s in pair.SIDES)
    ids = {positions[s + '_recess']['feature_id'] for s in pair.SIDES}
    assert len(ids) == 2
    assert positions['middle']['feature_id'] not in ids
    assert sorted(row['families'][i] for i in ids) == ['void', 'void']


@pytest.mark.parametrize('probe', PROBES)
def test_both_entrances_are_matched_by_physical_location(probe):
    row = twin.receipt(probe)
    known = pair.read(probe)
    opened = probe < PROBES[2]
    assert row['state']['dry_cells']
    pos = row['positions']
    assert len(row['parents']) == (1 if opened else 3)
    assert len(
        {pos[s]['feature_id'] for s in ('left_recess', 'right_recess', 'middle')}
    ) == len(row['parents'])
    assert list(row['families'].values()).count('mouth') == 1
    assert row['routes']['left_approach'] == row['routes']['right_approach']
    assert all(
        row['routes']['exit_' + k]['status'] == 'measured'
        for k in ('west', 'middle', 'east')
    )
    model = fixture('paired', probe)
    mirror = pair.reflection(model)
    for name, section in row['slices'].items():
        walls = known['slices'][name]['wall_atoms']
        left, course, right = [section['zones'][k] for k in ('left', 'common', 'right')]
        assert course['opening_ids'] == [row['opening']]
        assert not left['opening_ids'] and not right['opening_ids']
        assert sorted(map(int, course['walls_nm2'])) == walls['common']
        assert {mirror[int(i)] for i in left['walls_nm2']} == set(
            map(int, right['walls_nm2'])
        )
        if opened:
            assert sorted(row['families'].values()) == ['mouth', 'pocket']
            assert all(section['cuts'][s]['status'] == 'separating' for s in pair.SIDES)
        else:
            assert all(
                section['cuts'][s]['status'] == 'unavailable' for s in pair.SIDES
            )

        assert all(twin._pair(z['volume_nm3'])[0] > 0 for z in (course, left, right))
        twin.check_zones(section['zones'], mirror, row['opening'])
        if opened:
            (whole,) = row['parents'].values()
            twin.check_balance(section, whole, known['slices'][name]['distal'])


def test_reflection_compares_individual_wall_areas():
    row = twin.receipt(PROBES[0])
    zones = deepcopy(row['slices']['neck']['zones'])
    mirror = pair.reflection(fixture('paired', PROBES[0]))
    walls = zones['left']['walls_nm2']
    walls[next(iter(walls))] = ['1', '2']
    with pytest.raises(ArithmeticError, match='reflection'):
        twin.check_zones(zones, mirror, row['opening'])


@pytest.mark.parametrize('quantity', ['volume_nm3', 'walls_nm2'])
def test_the_two_course_halves_must_not_be_added_together(quantity):
    row = twin.receipt(PROBES[0])
    (whole,) = row['parents'].values()
    section = deepcopy(row['slices']['neck'])
    section['zones']['common'][quantity] = section['cuts']['left']['parts']['course'][
        quantity
    ]
    with pytest.raises(ArithmeticError):
        twin.check_balance(
            section, whole, pair.read(PROBES[0])['slices']['neck']['distal']
        )


@pytest.mark.parametrize('probe', PROBES)
def test_same_terminal_support_survives_a_second_independent_entrance(probe):
    terminal = replay.receipt(probe)
    paired = twin.receipt(probe)
    end_sites = fixture('terminal', probe).atoms
    sites = fixture('paired', probe).atoms
    for k, cut in terminal['slices'].items():
        if 'parts' in cut:
            distal = cut['parts']['recess']
        else:
            (distal,) = [
                p for p in terminal['parents'].values() if not p['opening_ids']
            ]
        by_center = {
            end_sites[int(i)].center: v for i, v in distal['walls_nm2'].items()
        }
        for side in pair.SIDES:
            zone = paired['slices'][k]['zones'][side]
            observed = {sites[int(i)].center: v for i, v in zone['walls_nm2'].items()}
            if side == 'left':
                observed = {pair.flip(p): a for p, a in observed.items()}
            assert observed.keys() == by_center.keys()
            for p, v in observed.items():
                assert replay._overlap(replay._pair(v), by_center[p])
            assert replay._overlap(
                replay._pair(zone['volume_nm3']), distal['volume_nm3']
            )


@pytest.mark.parametrize('probe', PROBES)
def test_one_mouth_does_not_select_a_unique_interior(probe):
    rows = [
        replay.receipt(probe, case=k)
        for k in ('terminal', 'lateral', 'larger_terminal')
    ]
    rows.append(twin.receipt(probe))
    open_neck = probe < PROBES[2]
    for row, ends in zip(rows, [1, 1, 1, 2], strict=True):
        roles = list(row['families'].values())
        assert roles.count('mouth') == roles.count('pocket') == 1
        assert roles.count('void') == (0 if open_neck else ends)
        assert row['positions']['middle']['access'] == 'open'
        interior = [p for k, p in row['positions'].items() if k.endswith('recess')]
        assert len(interior) == ends
        assert all(p['fit'] == 'free' for p in interior)
        assert {p['access'] for p in interior} == {'open' if open_neck else 'enclosed'}
        assert len(row['slices']) == (3 if open_neck else 1)
        for sample in row['slices'].values():
            cuts = list(sample['cuts'].values()) if 'cuts' in sample else [sample]
            assert len(cuts) == ends
            for cut in cuts:
                if open_neck:
                    assert cut['status'] == 'separating'
                    assert cut['parts']['course']['opening_ids'] == [row['opening']]
                    assert cut['parts']['recess']['opening_ids'] == []
                else:
                    assert cut['status'] == 'unavailable'


@pytest.mark.parametrize('probe', PROBES)
def test_displayed_volume_uses_each_center_once(probe):
    from devtools.benchlab.plot_paired_recess import volumes

    a, m, b = volumes(probe)
    lo, hi = map(F, pair.read(probe)['full']['volume_nm3'])
    assert a == pytest.approx(b, abs=1e-8)
    assert a < m and 1000 * float(lo) - 1e-9 <= a + m + b <= 1000 * float(hi) + 1e-9
