"""Check mouth-conditioned walking statistics against finite propagation."""

import numpy as np
import pytest

from devtools.benchlab.pinhole_kinetics import conditional_time, moments, replay


def test_frozen_pinhole_reproduces_origin_and_both_entries_with_checked_tail():
    panel = replay()
    equal = panel['rules']['equal']
    area = panel['rules']['area']
    assert equal['origin']['exit_probability']['small'] == pytest.approx(
        0.3074, abs=5e-5
    )
    assert area['origin']['exit_probability']['small'] == pytest.approx(
        0.0335, abs=5e-5
    )
    assert equal['origin']['mean_steps'] == pytest.approx(114.47, abs=0.005)
    assert area['origin']['mean_steps'] == pytest.approx(246.54, abs=0.005)
    a = area['entry_large']
    b = area['entry_small']
    assert a['exit_probability']['small'] == pytest.approx(0.007071, abs=5e-7)
    assert b['exit_probability']['large'] == pytest.approx(0.426964, abs=5e-7)
    assert a['exit_mean_steps']['small'] == pytest.approx(266.41, abs=0.005)
    assert a['exit_mean_steps']['small'] == pytest.approx(b['exit_mean_steps']['large'])
    assert a['median_steps'] == 3 and b['median_steps'] == 4
    assert a['survival_samples']['1'] == pytest.approx(0.5150, abs=5e-5)
    assert a['reaches_origin'] == pytest.approx(0.2081, abs=5e-5)
    assert b['reaches_origin'] == pytest.approx(0.4355, abs=5e-5)
    assert area['uniform_entry_large']['exit_probability']['small'] == pytest.approx(
        0.0089, abs=5e-5
    )
    assert area['uniform_entry_small']['exit_probability']['large'] == pytest.approx(
        0.4342, abs=5e-5
    )
    for rows in panel['rules'].values():
        for row in rows.values():
            assert row['tail_probability'] < 1e-13
            assert row['tail_first_moment_bound'] < 1e-8
            assert row['max_probability_error'] < 1e-10
            assert row['max_time_moment_error'] < 1e-8
            assert row['mean_steps'] == pytest.approx(row['visit_sum'])


def test_three_state_waiting_first_arrival_flight_and_zero_success():
    # Reflecting chamber A and neck are transient, while B is absorbing.
    # The waits 3 and 1 are in an arbitrary common time unit.
    p = np.array([[0.0, 1.0], [0.5, 0.0]])
    boundary = np.array([[0.0, 0.0], [0.5, 0.0]])
    hit, moment = moments(p, boundary, [3.0, 1.0])
    assert hit[:, 0] == pytest.approx([1, 1])
    assert moment[:, 0] == pytest.approx([8, 5])
    assert hit[:, 1].tolist() == moment[:, 1].tolist() == [0, 0]

    # Restrict one excursion to the neck, with failure on return to A.
    hit, moment = moments(np.zeros((1, 1)), np.array([[0.5, 0.5, 0.0]]), [1.0])
    assert hit[0, 1] == 0.5
    assert conditional_time(hit[0, 1], moment[0, 1]) == 1
    assert conditional_time(hit[0, 2], moment[0, 2]) is None
