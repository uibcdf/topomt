"""Test a fixed conductance law against independent interval first-passage times."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

from topomt._ackredit import attributed, scientific_call

PROTOCOL = 'dce3cbf5418849510c5998fb5c28b4c5f00429eeace12084dc1877ac5355793b'
PATH = (
    Path(__file__).resolve().parents[2]
    / 'devguide/evidence/diffusive_interval_v1/protocol.md'
)
GRIDS = (8, 16, 32, 64)


def _mean_grid(length: F, diffusion: F, cells: int, reflect_left: bool) -> float:
    h = float(length / cells)
    # Unit cross-sectional area. From a cell center to a physical
    # absorbing endpoint the distance is h/2.
    conductance = float(diffusion) / h
    left = np.full(cells, conductance)
    right = left.copy()
    left[0] = 0 if reflect_left else 2 * conductance
    right[-1] = 2 * conductance
    band = np.zeros((3, cells))
    band[0, 1:] = -right[:-1]
    band[1] = left + right
    band[2, :-1] = -left[1:]
    t = scientific_call('scipy', solve_banded, (1, 1), band, np.full(cells, h))
    starts = t[: cells // 4] if reflect_left else t[-cells // 4 :]
    return float(starts.mean())


def _profile(length: F, diffusion: F, reflect_left: bool) -> dict:
    a, b = (F(0), length / 4) if reflect_left else (3 * length / 4, length)
    mean_x2 = (a**2 + a * b + b**2) / 3
    constant = length**2 if reflect_left else length * (a + b) / 2
    exact = (constant - mean_x2) / (2 * diffusion)
    grids = []
    for n in GRIDS:
        measured = _mean_grid(length, diffusion, n, reflect_left)
        error = abs(measured - float(exact))
        grids.append(
            dict(
                cells=n,
                mean_ns=measured,
                absolute_error_ns=error,
                relative_error=error / float(exact),
            )
        )
    return dict(
        length_nm=str(length),
        diffusivity_nm2_per_ns=str(diffusion),
        left_end='reflecting' if reflect_left else 'absorbing',
        starting_interval_nm=list(map(str, (a, b))),
        analytic_mean_ns=float(exact),
        grids=grids,
    )


def _local_departure(h: F, diffusion: F) -> dict:
    exact = []
    for offset in (F(1, 8), F(1, 2), F(7, 8)):
        x = offset * h
        mean = x * (h - x) / (2 * diffusion)
        second = (h**3 * x - 2 * h * x**3 + x**4) / (12 * diffusion**2)
        exact.append(
            dict(
                fractional_position=float(offset),
                right_exit_probability=float(offset),
                mean_ns=float(mean),
                coefficient_of_variation=sqrt(second / mean**2 - 1),
            )
        )
    return dict(
        width_nm=str(h),
        diffusion=exact,
        jump=dict(
            mean_ns=float(h**2 / (2 * diffusion)),
            right_exit_probability=0.5,
            coefficient_of_variation=1,
        ),
    )


@attributed('component_analysis', route='benchlab')
def replay() -> dict:
    """Replay the frozen interval, diffusion scaling and local entry controls."""
    if sha256(PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The interval-study protocol changed')
    return dict(
        schema='topomt.benchlab.diffusive-interval/1',
        protocol_sha256=PROTOCOL,
        profiles=dict(
            primary=_profile(F(1), F(1, 25), True),
            double_diffusivity=_profile(F(1), F(2, 25), True),
            held_out=_profile(F(3, 2), F(1, 25), False),
        ),
        local_departures=_local_departure(F(1, 32), F(1, 25)),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    data = replay()
    with args.output.open('x') as file:
        json.dump(data, file, indent=2, sort_keys=True)
        file.write('\n')
