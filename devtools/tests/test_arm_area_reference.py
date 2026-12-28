"""Certify the area comparison before using DFND to read either arm."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import arm_area_reference as ref
from devtools.benchlab import staggered_window
from devtools.reference_validator.model import point


def test_local_profile_and_more_distant_windows_are_different_questions():
    checks = ref.reference()['cases']
    for name, control in checks.items():
        areas = control['stations']
        assert len(areas) == 16

        def change_at(x, step):
            before, here, after = (
                tuple(map(F, areas[str(t)]['area_nm2']))
                for t in (x - step, x, x + step)
            )
            assert max(before[0], here[0]) > min(before[1], here[1])
            assert max(after[0], here[0]) > min(after[1], here[1])
            return here[1] < before[0], here[1] < after[0]

        for step in (F(1, 64), F(1, 32)):
            assert change_at(F(1, 2), step) == (True, True)
            assert change_at(F(39, 32), step) == (True, False)
            assert change_at(F(5, 4), step) == (True, True)
            assert change_at(F(41, 32), step) == (False, True)
        assert change_at(F(5, 4), F(1, 4)) == (True, name == 'reopening')
        for row in areas.values():
            a, b = map(F, row['area_nm2'])
            lo, hi = map(F, row['grid_nm2'])
            assert 0 < lo <= a <= b <= hi and b - a < F(1, 10**18)
            assert len(set(row['wall_indices'])) == 4
        assert float(F(areas['5/4']['area_nm2'][0])) * 100 == pytest.approx(
            0.47519421, abs=1e-8
        )
    left, right = (case['stations'] for case in checks.values())
    assert [x for x in left if left[x]['area_nm2'] != right[x]['area_nm2']] == ['3/2']


def test_a_missing_wall_or_extra_obstacle_disqualifies_the_arc_formula():
    model = staggered_window.arms()[0]['contracting']
    station = F(5, 4)
    atoms = tuple(a for a in model.atoms if a.center != point((F(39, 32), F(1, 4), 0)))
    with pytest.raises(ValueError, match='disks'):
        ref.section(replace(model, atoms=atoms), station)
    intruder = replace(model.atoms[0], center=point((station, 0, 0)))
    with pytest.raises(ValueError, match='disks'):
        ref.section(replace(model, atoms=(intruder, *model.atoms[1:])), station)
    with pytest.raises(ValueError, match='enclose|disks'):
        ref.section(replace(model, probe=F(1, 32)), station)
