"""Distinguish wall-guided reach from free-space reach and capture."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.surface_shelf_to_core import CASES, PROBES, capture_strip, study


def test_strip_diffusion_matches_independent_series_under_refinement():
    strip = capture_strip()
    assert strip['series'] == pytest.approx([0.26098420934, 0.05509001558], abs=5e-11)
    errors = [r['max_absolute_error'] for r in strip['grids']]
    assert errors[0] > errors[1] > errors[2]
    assert errors[-1] < 4e-5


def test_strip_records_reached_sparse_solver():
    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('shelf capture strip'):
        info = capture_strip()['scientific_attribution']
    assert info['references']
    assert any(ref['context']['software'] == 'scipy' for ref in info['references'])


@pytest.mark.parametrize('case', CASES)
def test_shelf_fixture_preserves_distinct_capture_outcomes(case):
    row = study(case, PROBES[0], backend='python')
    assert len(row['landings']) == 3
    assert set(row['source_regions']) >= {'middle', 'north', 'south'}
    for landing, walk in row['walk'].items():
        assert sum(walk['outcomes'].values()) == pytest.approx(1)
        assert walk['propagation_tail'] < 1e-11
        assert walk['joint_step_error'] < 1e-10
        assert row['landings'][landing]['area_nm2'] == str(F(1, 32768) ** 2)
    north = row['walk']['north']
    if case == 'attached':
        assert row['wall_reach']['status'] == 'connected'
        assert north['entrance_probability'] == pytest.approx(F(3, 7))
        assert north['outcomes']['core'] == pytest.approx(F(1, 7))
        assert row['walk']['middle']['outcomes']['core'] == pytest.approx(F(2, 21))
        assert north['outcomes']['recross'] > 0
        assert north['conditional_steps_to_core'] > 1
        assert row['paths']['north_to_entrance']['dfn_crossed_patches']
    else:
        assert north['entrance_probability'] == north['outcomes']['core'] == 0
        assert north['conditional_steps_to_core'] is None
        if case == 'detached':
            assert row['wall_reach']['status'] == 'separate'
            assert row['wall_reach']['wide_status'] == 'unresolved'
            assert row['free_core_route']
            assert row['paths']['over_wall_gap']['dfn_crossed_patches']
        else:
            assert row['wall_reach']['status'] == 'no_core_on_declared_support'
    assert north['outcomes']['ocean'] > 0
    assert row['walk']['middle']['outcomes']['detach'] > 0
