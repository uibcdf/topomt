"""Compare route scales and physical terminal roles independently of opening IDs."""

from fractions import Fraction as F

from devtools.benchlab import route_window_policy as policy


def test_same_opening_can_have_both_terminal_roles_and_lateral_access():
    profile = policy._lattice_control(1, 'python')
    left, right = [set(side['opening_ids']) for side in profile['terminal_sides']]
    assert len(left) == 1 and left == right
    edge = profile['mixed_edge']
    assert edge['role'] == 'ambiguous'
    assert edge['roles'] == ['lateral', 'terminal_b']
    for window in profile['windows'].values():
        assert window['status'] == 'lateral_access'
        assert {w['role'] for w in window['witnesses']} >= {'lateral', 'terminal_b'}
        assert set(window['opening_ids']) == left


def test_fixed_width_and_probe_diameter_can_differ_on_the_same_route():
    profile = policy._transfer('python')
    windows = profile['windows']
    assert windows['fixed_3_angstrom']['status'] == 'lateral_access'
    center = windows['one_probe_diameter']
    assert center['status'] == 'no_hull_access'
    assert center['caps_reached'] == ['lower', 'upper']
    assert windows['two_probe_diameters']['status'] == 'lateral_access'
    assert F(center['reference']['cover_power_upper_nm2']) == -F(1, 1024)


def test_covering_lateral_faces_can_leave_access_to_the_terminal_face():
    profile = policy._lattice_control(3, 'python')
    end = profile['terminal_only_control']
    assert end['status'] == 'terminal_only'
    assert {w['role'] for w in end['witnesses']} == {'terminal_b'}
    assert F(end['reference']['side_cover_power_upper_nm2']) < 0
