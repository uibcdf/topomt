"""Analytic controls for state projections of two matched gate observations."""

import numpy as np
import pytest

from devtools.benchlab.conformational_msm import gate_association
from topomt import pyunitwizard as puw


@pytest.mark.parametrize('stay, decay', [(0.90, 0.80), (0.60, 0.20)])
@pytest.mark.parametrize('steps', [0, 1, 2])
def test_opposing_gates_have_the_same_populations_and_different_relaxation(
    stay, decay, steps
):
    transition = [[stay, 1 - stay], [1 - stay, stay]]
    result = gate_association(
        transition,
        [0.5, 0.5],
        [[(1, 0)], [(0, 1)]],
        lag_time=puw.quantity(2000, 'fs'),
        lag_steps=steps,
    )
    assert result['observed_covariance_at_zero'] == pytest.approx(-0.25)
    assert result['within_state_covariance_at_zero'] == 0
    assert result['projected_covariance'] == pytest.approx(-0.25 * decay**steps)
    assert result['projected_correlation'] == pytest.approx(-(decay**steps))
    assert result['model_lag_ps'] == pytest.approx(2)
    assert result['elapsed_ps'] == pytest.approx(2 * steps)


def test_merged_state_preserves_measured_same_frame_dependence():
    result = gate_association(
        [[1]], [1], [[(1, 0), (0, 1)]], lag_time=puw.quantity(2, 'ps')
    )
    assert result['members_per_state'] == [2]
    assert result['state_means'] == [[0.5, 0.5]]
    assert result['projected_covariance'] == 0
    assert result['projected_correlation'] is None
    assert result['within_state_covariance_at_zero'] == -0.25
    assert result['observed_covariance_at_zero'] == -0.25


def test_binary_observations_keep_their_counts_across_storage_dtypes():
    pairs = np.array([(1, 0), (0, 1), (0, 1)], dtype=np.float16)
    result = gate_association([[1]], [1], [pairs], lag_time=puw.quantity(1, 'ps'))
    assert result['state_means'][0] == pytest.approx([1 / 3, 2 / 3], abs=1e-14)
    assert result['observed_covariance_at_zero'] == pytest.approx(-2 / 9, abs=1e-14)


def test_state_means_and_paired_members_can_have_opposite_covariance_signs():
    result = gate_association(
        [[0.9, 0.1], [0.2, 0.8]],
        [2 / 3, 1 / 3],
        [[(1, 0), (0, 1)], [(1, 1)]],
        lag_time=puw.quantity(1, 'ps'),
        lag_steps=0,
    )
    assert result['projected_covariance'] == pytest.approx(1 / 18)
    assert result['within_state_covariance_at_zero'] == pytest.approx(-1 / 6)
    assert result['observed_covariance_at_zero'] == pytest.approx(-1 / 9)


def test_unequal_populations_members_and_directed_transitions():
    # Stationary flows along 0 -> 1 -> 2 -> 0 are each 1/6 per lag.
    t = np.array([[2 / 3, 1 / 3, 0], [0, 1 / 2, 1 / 2], [1, 0, 0]])
    pi = np.array([1 / 2, 1 / 3, 1 / 6])
    members = [[(1, 0)], [(0, 1), (0, 1)], [(0, 0)]]

    def project(matrix, weights, pairs):
        return gate_association(matrix, weights, pairs, lag_time=puw.quantity(1, 'ps'))

    forward = project(t, pi, members)
    # P(A now, B next) = 1/6 versus P(B now, A next) = 0.
    assert forward['projected_covariance'] == pytest.approx(0, abs=1e-15)
    reversed_sites = [[(b, a) for a, b in group] for group in members]
    assert project(t, pi, reversed_sites)['projected_covariance'] == pytest.approx(
        -1 / 6
    )
    perm = [2, 0, 1]
    permuted = project(t[np.ix_(perm, perm)], pi[perm], [members[i] for i in perm])
    for key in (
        'observed_covariance_at_zero',
        'projected_covariance',
        'projected_correlation',
    ):
        assert permuted[key] == pytest.approx(forward[key], abs=1e-15)
    assert forward['observed_covariance_at_zero'] == pytest.approx(-1 / 6)
    assert forward['members_per_state'] == [1, 2, 1]


def test_reversible_three_state_model_has_the_same_lagged_covariance_in_both_directions():
    # Detailed balance gives equilibrium flow 1/12 on each neighboring pair.
    t = [[5 / 6, 1 / 6, 0], [1 / 4, 1 / 2, 1 / 4], [0, 1 / 2, 1 / 2]]
    gates = [(1, 0), (0, 0), (0, 1)]
    for indicators in (gates, [(b, a) for a, b in gates]):
        result = gate_association(
            t,
            [1 / 2, 1 / 3, 1 / 6],
            [[pair] for pair in indicators],
            lag_time=puw.quantity(1, 'ps'),
            lag_steps=2,
        )
        assert result['projected_covariance'] == pytest.approx(-1 / 16)


@pytest.mark.parametrize(
    'replacement, message',
    [
        ({'transition': [[0.8, 0.3], [0.2, 0.8]]}, 'row'),
        ({'transition': [[1.1, -0.1], [0.2, 0.8]]}, 'probabilit'),
        ({'populations': [0.8, 0.2]}, 'stationary'),
        ({'members': [[(1, 0)], []]}, 'paired'),
        ({'members': [[(1, None)], [(0, 1)]]}, 'paired'),
        ({'members': [np.ma.array([[1, 0]], mask=[[0, 1]]), [(0, 1)]]}, 'paired'),
        (
            {
                'transition': np.ma.array(
                    [[0.8, 0.2], [0.2, 0.8]], mask=[[0, 1], [0, 0]]
                )
            },
            'probabilit',
        ),
        ({'lag_time': puw.quantity(2, 'nm')}, 'time'),
        ({'lag_time': puw.quantity(float('inf'), 'ps')}, 'time'),
        ({'lag_steps': -1}, 'lag_steps'),
    ],
)
def test_receiving_rejects_invalid_models_and_missing_observations(
    replacement, message
):
    args = dict(
        transition=[[0.8, 0.2], [0.2, 0.8]],
        populations=[0.5, 0.5],
        members=[[(1, 0)], [(0, 1)]],
        lag_time=puw.quantity(1, 'ps'),
    )
    with pytest.raises(ValueError, match=message):
        gate_association(**(args | replacement))
