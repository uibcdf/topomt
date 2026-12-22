"""Check finite-band exit distributions and the renewal clock."""

import gzip
import json
from hashlib import sha256

import numpy as np
import pytest

from devtools.benchlab.square_window_reference import CASE
from devtools.benchlab.tube_diffusion_reference import read_case
from devtools.benchlab.tube_entry_bands import Grid, band, profiles


def test_first_passage_kernel_recovers_interval_and_reflection():
    # A one-dimensional empty strip on five sites, two absorbing ends.
    grid = Grid.line(4)
    result = band(grid, 0, 4, (2,), spectral=True)
    row = result.laws[2]
    assert row.probability == pytest.approx(np.full((1, 2), 0.5))
    assert row.first.sum() == pytest.approx(1 / 8 / 0.04)
    assert row.second.sum() - row.first.sum() ** 2 > 0
    assert np.all(row.transforms > 0)
    assert np.all(row.transforms[1] < row.transforms[0])
    for endpoint in (0, 4):
        arrivals = result.transfers[endpoint]
        assert arrivals.probability == pytest.approx(0.5)


def test_entry_side_changes_local_time_and_renewal_preserves_tube_symmetry():
    row = profiles(read_case('straight'), 64, divisions=1)
    center = row['local'][str(3 / 4)]
    low, high = (center['laws'][side] for side in ('from_low', 'from_high'))
    assert low['exit_high'] == pytest.approx(1 - high['exit_high'], abs=1e-10)
    assert low['conditional_low_ns'] == pytest.approx(high['conditional_high_ns'])
    assert low['incoming_success'] > 0
    assert center['laws']['uniform']['laplace'][0]['joint_high'] > 0
    for model in row['whole_tube'].values():
        assert model['center']['exit_high'] == pytest.approx(0.5, abs=1e-9)
        assert model['near_low']['mean_ns'] == pytest.approx(
            model['near_high']['mean_ns']
        )


def test_frozen_reduction_matches_whole_tube_while_local_times_keep_resolution_error():
    blob = (CASE / 'finite_entry_bands_v1.json.gz').read_bytes()
    assert sha256(blob).hexdigest() == (
        'cf0f26380aae47936ae794d003ef728220b161e90f9728adaafaed3fa5530cb7'
    )
    results = json.loads(gzip.decompress(blob))['cases']
    for label, case in results.items():
        for profile in case['divisions'].values():
            grid = profile['grids'][-1]
            assert grid['cells_per_nm'] == (512 if label == 'straight' else 256)
            assert all(
                row['relative_mean_error'] < 0.01 and row['exit_high_error'] < 0.00042
                for row in grid['scores'].values()
            )
    step = results['two_chambers']['divisions']['2']['grids']
    prior = step[0]['local']['-0.125']['laws']['from_low']
    refined = step[-1]['local']['-0.125']['laws']['from_low']
    assert abs(refined['mean_ns'] / prior['mean_ns'] - 1) > 0.04
