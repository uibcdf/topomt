"""Check a Cartesian diffusion reference and an entry-face clock on strict DFN."""

import gzip
import json
from hashlib import sha256

import pytest

from devtools.benchlab.square_window_reference import CASE
from devtools.benchlab.tube_diffusion_reference import read_case, reference
from devtools.benchlab.tube_diffusive_clock import clock, compare


def test_cartesian_diffusion_respects_both_original_end_caps():
    result = reference(read_case('straight'), 32)
    front, back = (result['starts'][key] for key in ('near_low', 'near_high'))
    assert front['exit_high'] < 0.15
    assert back['exit_high'] == pytest.approx(1 - front['exit_high'], rel=1e-8)
    assert back['mean_ns'] == pytest.approx(front['mean_ns'], rel=1e-8)
    assert result['starts']['center']['exit_high'] == pytest.approx(0.5, rel=1e-8)
    assert result['starts']['center']['mean_ns'] > front['mean_ns']
    assert result['numerical_error_bound']['mean_ns'] < 1e-5


def test_folded_lattice_represents_the_same_symmetric_problem():
    case = read_case('straight')
    full = reference(case, 64)
    folded = reference(case, 64, folded=True)
    assert full['transient_sites'] == folded['represented_sites']
    assert folded['transient_sites'] < full['transient_sites']
    assert full['edges_to_caps'] == folded['edges_to_caps']
    for label, observed in full['starts'].items():
        assert folded['starts'][label] == pytest.approx(observed, rel=1e-8)


def test_entry_face_model_preserves_mass_and_interior_steady_harmonics():
    result = clock(read_case('two_chambers'))
    assert result['regional_total_nm3'] == pytest.approx(result['entry_face_total_nm3'])
    assert result['states']['entry_face'] > result['states']['region']
    for label in ('interior_low', 'center', 'interior_high'):
        assert result['starts'][label]['region']['exit_high'] == pytest.approx(
            result['starts'][label]['entry_face']['exit_high']
        )
    for row in result['starts'].values():
        assert row['region']['mean_ns'] > 0
        assert row['entry_face']['mean_ns'] > 0
    assert result['starts']['near_low']['entry_face']['entry_ports'] > 0


def test_frozen_tube_receipts_separate_exit_probabilities_from_time_qualification():
    blob = (CASE / 'diffusive_clock_v1.json.gz').read_bytes()
    assert sha256(blob).hexdigest() == (
        '918e501c1b6cacedfc870487bd9db136132e17c4035e4f9a505afb20122faffe'
    )
    rows = json.loads(gzip.decompress(blob))['observations']
    for reference_name, clock_name in (
        ('straight_reference', 'straight_clock'),
        ('held_out_reference', 'held_out_clock'),
        ('held_out_reference', 'held_out_buried_clock'),
    ):
        expected, clock_result = rows[reference_name], rows[clock_name]
        assert expected['resolution_agreed']
        scores = compare(expected, clock_result)
        assert scores == clock_result['comparison']
        for row in scores.values():
            assert row['max_exit_high'] < 0.05
            assert row['max_relative_mean'] > 0.1
            assert row['passes'] is False
    original, remeshed = (
        rows[name] for name in ('held_out_clock', 'held_out_buried_clock')
    )
    assert original['model_sha256'] != remeshed['model_sha256']
    assert original['regional_total_nm3'] == pytest.approx(
        remeshed['regional_total_nm3'], rel=1e-12
    )
