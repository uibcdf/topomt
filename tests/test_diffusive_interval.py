"""Qualify the clock on an interval and detect entry-dependent departures."""

import pytest

from devtools.benchlab.diffusive_interval import replay


def test_reflection_and_held_out_absorption_converge_to_analytic_times():
    rows = replay()['profiles']
    for key in ('primary', 'held_out'):
        errors = [r['absolute_error_ns'] for r in rows[key]['grids']]
        assert all(3.9 < a / b < 4.1 for a, b in zip(errors, errors[1:]))
        assert rows[key]['grids'][-1]['relative_error'] < 0.002
    assert rows['primary']['analytic_mean_ns'] == pytest.approx(1175 / 96)
    assert rows['held_out']['analytic_mean_ns'] == pytest.approx(375 / 128)
    assert rows['double_diffusivity']['grids'][-1]['mean_ns'] == pytest.approx(
        rows['primary']['grids'][-1]['mean_ns'] / 2
    )


def test_cell_exit_remembers_where_the_probe_entered():
    local = replay()['local_departures']
    assert [r['right_exit_probability'] for r in local['diffusion']] == [
        0.125,
        0.5,
        0.875,
    ]
    assert local['jump']['right_exit_probability'] == 0.5
    through_middle = local['diffusion'][1]
    assert local['jump']['mean_ns'] == pytest.approx(4 * through_middle['mean_ns'])
    assert through_middle['coefficient_of_variation'] == pytest.approx((2 / 3) ** 0.5)
    assert local['jump']['coefficient_of_variation'] == 1
