import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.adjacent_chamber_necks import CASE, _tied_minima, adjacent_model
from devtools.benchlab.chamber_boundary_sections import _stations, serial_model


def test_dyadic_phase_shifts_the_same_number_of_interior_stations():
    step = F(1, 32)
    aligned = _stations(F(3, 4), step, F(0))
    shifted = _stations(F(3, 4), step, F(1, 2))
    assert len(aligned) == len(shifted) == 20
    assert all(b - a == step / 2 for a, b in zip(aligned, shifted, strict=True))
    assert shifted[-1] < F(3, 4)


def test_pair_reports_overlapping_minima_below_both_flanking_samples():
    bounds = [(F(3), F(4)), (F(1), F(2)), (F(3, 2), F(2)), (F(3), F(4)), (F(1), F(2))]
    assert _tied_minima(bounds) == [(1, 2)]
    bounds[2] = (F(2) + F(1, 64), F(5, 2))
    assert not _tied_minima(bounds)


def test_adjacent_control_moves_only_the_distal_radii():
    old, new = serial_model(), adjacent_model()
    assert len(old.atoms) == len(new.atoms) == 108
    assert old.probe == new.probe and old.domain == new.domain
    moved = []
    for a, b in zip(old.atoms, new.atoms, strict=True):
        assert (a.source_id, a.center) == (b.source_id, b.center)
        if a.radius != b.radius:
            moved.append((a.center[0], a.radius, b.radius))
    assert moved.count((F(1, 2), F(1, 8), F(9, 64))) == 4
    assert moved.count((F(3, 4), F(9, 64), F(1, 8))) == 4
    assert len(moved) == 8


def test_registered_study_retains_the_misplaced_and_unresolved_boundaries():
    raw = (CASE / 'reference_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == 'da7f23f43a246ec002ad907fcf05db19d70e98516e442dddfca23edb36dee950'
    )
    reference = json.loads(gzip.decompress(raw))
    predicted_raw = (CASE / 'predictions_v1.json.gz').read_bytes()
    assert reference['predictions_sha256'] == sha256(predicted_raw).hexdigest()
    predicted = json.loads(gzip.decompress(predicted_raw))
    assert predicted['cases']['adjacent']['model_sha256'] == adjacent_model().digest
    adjacent = reference['scores']['adjacent']
    for phase, error in [('0', '1/4'), ('1/4', '33/128')]:
        assert adjacent[phase]['east']['area'] == dict(
            status='misplaced', error_nm=error
        )
        assert (
            adjacent[phase]['east']['radius']['status'] == 'within_sampling_tolerance'
        )
    for case in reference['scores'].values():
        for arm in case['1/2'].values():
            assert arm['area']['status'] == arm['radius']['status'] == 'unresolved'
    east = predicted['cases']['adjacent']['phases']['1/2']['east']
    assert east['overlapping_minima_pairs_nm'][0] == ['15/64', '17/64']
    assert reference['paired_threshold_diagnostic']['no_fixed_threshold']
    h = reference['held_out']
    assert h['qualified_geometry'] and h['native_agrees']
    assert h['critical_radii_nm'] == {'distal': '7/64', 'proximal': '1/8'}
    assert h['whole_region_limit']['minimum_error_nm3'] == ['0', '0']
