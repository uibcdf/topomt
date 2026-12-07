"""BenchLab projection of paired gate observations on a supplied stationary MSM."""

from collections.abc import Sequence
from numbers import Integral, Real
from typing import Any

import numpy as np
from numpy.typing import ArrayLike

from topomt import pyunitwizard as puw


def _probabilities(values):
    array = np.asarray(values)
    if (
        np.ma.is_masked(values)
        or array.dtype.kind not in 'biuf'
        or not np.isfinite(array).all()
    ):
        raise ValueError('Expected finite probabilities')
    if np.any((array < 0) | (array > 1)):
        raise ValueError('Expected probabilities between zero and one')
    return array.astype(float, copy=False)


def _model_lag_ps(lag_time):
    if not puw.is_quantity(lag_time) or not puw.check(
        lag_time, dimensionality={'[T]': 1}
    ):
        raise ValueError('The model lag requires explicit time units')
    raw = np.asarray(puw.get_value(lag_time))
    if (
        raw.ndim != 0
        or isinstance(raw.item(), bool)
        or not isinstance(raw.item(), Real)
    ):
        raise ValueError('The model lag must be a scalar time')
    value = float(puw.get_value(lag_time, to_unit='ps'))
    if not np.isfinite(value) or value <= 0:
        raise ValueError('The model lag must be a finite positive time')
    return value


def gate_association(
    transition: ArrayLike,
    populations: ArrayLike,
    members: Sequence[ArrayLike],
    *,
    lag_time: Any,
    lag_steps: int = 1,
) -> dict[str, Any]:
    """Project two gate indicators onto a conformational state model.

    Parameters
    ----------
    transition, populations
        Row-stochastic matrix and its normalized, positive stationary weights.
    members
        One group per state. Each row contains gate A and gate B measured on
        the same structure, each coded 0 or 1. Members have equal weight
        within their state. Population weights determine the ensemble.
    lag_time, lag_steps
        Physical lag of the supplied matrix and number of successive lags.

    Returns
    -------
    dict
        Covariance of the state means from A now to B at the given lag. Its
        correlation uses the standard deviations of those means and is null
        for a constant observable. The same-frame and within-state covariances
        use the actual pairs. Member counts retain the receiving coverage.

    Raises
    ------
    ValueError
        The probabilities, paired observations or time model are invalid.
    """
    matrix = _probabilities(transition)
    weights = _probabilities(populations)
    n = len(weights) if weights.ndim == 1 else 0
    if n == 0 or matrix.shape != (n, n):
        raise ValueError('Expected a square transition matrix and one weight per state')
    if not np.allclose(matrix.sum(axis=1), 1, rtol=0, atol=1e-12):
        raise ValueError('Each transition row must sum to one')
    if np.any(weights == 0) or not np.isclose(weights.sum(), 1, rtol=0, atol=1e-12):
        raise ValueError('State populations must be positive and sum to one')
    if not np.allclose(weights @ matrix, weights, rtol=0, atol=1e-12):
        raise ValueError(
            'State populations must be stationary for this transition matrix'
        )
    if (
        isinstance(lag_steps, bool)
        or not isinstance(lag_steps, Integral)
        or lag_steps < 0
    ):
        raise ValueError('lag_steps must be a nonnegative integer')
    lag_ps = _model_lag_ps(lag_time)

    if len(members) != n:
        raise ValueError('Every state must supply paired gate observations')
    means = np.empty((n, 2))
    within = np.empty(n)
    counts = []
    for i, group in enumerate(members):
        pairs = np.asarray(group)
        if (
            np.ma.is_masked(group)
            or pairs.ndim != 2
            or pairs.shape[1] != 2
            or len(pairs) == 0
            or pairs.dtype.kind not in 'biuf'
            or not np.isin(pairs, [0, 1]).all()
        ):
            raise ValueError(f'State {i} requires paired binary gate observations')
        counts.append(len(pairs))
        means[i] = pairs.mean(axis=0, dtype=np.float64)
        centered_pairs = pairs - means[i]
        within[i] = np.mean(centered_pairs[:, 0] * centered_pairs[:, 1])

    a, b = (means - weights @ means).T
    between_at_zero = (weights * a) @ b
    projected = (weights * a) @ np.linalg.matrix_power(matrix, int(lag_steps)) @ b
    within_at_zero = weights @ within
    correlation = None
    if np.all(np.ptp(means, axis=0) > 0):
        correlation = float(projected / np.sqrt((weights @ a**2) * (weights @ b**2)))
    return dict(
        lag_steps=int(lag_steps),
        model_lag_ps=lag_ps,
        elapsed_ps=int(lag_steps) * lag_ps,
        members_per_state=counts,
        state_means=means.tolist(),
        projected_covariance=float(projected),
        projected_correlation=correlation,
        within_state_covariance_at_zero=float(within_at_zero),
        observed_covariance_at_zero=float(between_at_zero + within_at_zero),
    )
