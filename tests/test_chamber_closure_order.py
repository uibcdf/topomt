import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.chamber_closure_order import (
    CASE,
    _possible_first,
    _span_volume,
    offset_model,
)
from devtools.benchlab.chamber_radius_boundaries import wide_window_model


def test_first_station_preserves_ties_and_boundary_touching():
    intervals = [(F(1, 4), F(1, 2)), (F(1, 2), F(2, 3)), (F(3, 4), F(1))]
    assert _possible_first(intervals) == [0, 1]
    assert _possible_first(intervals[1:]) == [0]
    assert _possible_first([]) == []
    assert _possible_first([None, intervals[0]]) is None


def test_checked_span_is_smaller_at_larger_probe():
    model = wide_window_model()
    a, b = F(1, 4), F(1, 2)
    open_lower, open_upper = _span_volume(model, a, b)
    cut_lower, cut_upper = _span_volume(replace(model, probe=F(65, 512)), a, b)
    assert 0 < cut_lower <= cut_upper < open_lower <= open_upper <= (b - a) / 16


def _read(path: Path) -> dict:
    with gzip.open(path, 'rt') as archive:
        return json.load(archive)


def test_offset_transfer_keeps_an_open_path_past_straight_segment_contact():
    cases = _read(CASE / 'measurements_v1.json.gz')['cases']
    assert len(cases) == 6
    assert all(
        r['first_closures'] == r['smallest_open_sections'] for r in cases.values()
    )
    offset = cases['offset']
    assert offset['first_closures'] == [2]
    assert offset['model_sha256'] == offset_model().digest
    section = offset['sections'][0]
    assert F(section['distance_nm']) == F(1, 4)
    assert F(section['segment_contact_nm'][1]) < F(65, 512)
    assert F(65, 512) < F(section['section_closure_nm'][0])
    checks = _read(CASE / 'offset_reference_v1.json.gz')
    assert checks['native']['model_sha256'] == offset['model_sha256']
    assert checks['open_chamber']['openings'] == checks['open_hull']['openings'] == 4
    assert not checks['lateral_axis_free']
    assert checks['lateral_shifted_path_free']
    assert checks['exact_window_plane_covered_at_late']
    cuts = checks['independent']['cuts']
    assert all(cut['native_agrees'] for cut in cuts.values())
    assert cuts['lateral']['witness_states']['span_1'] == 'center'
    assert cuts['late']['witness_states']['span_1'] == 'other'


def test_nearby_span_has_positive_certified_volume_inside_slab_bounds():
    nearby = _read(CASE / 'measurements_v1.json.gz')['cases']['nearby']
    span = nearby['spans'][1]
    reference = _read(CASE / 'nearby_span_v1.json.gz')
    assert reference['span_nm'] == span['interval_nm']
    lo, hi = map(F, span['lateral_volume_nm3'])
    checked = reference['checked']
    lower, upper = map(F, checked['volume_nm3'])
    assert lo == 0 < lower <= upper <= hi
    assert checked['regions'] == 1
    assert checked['openings'] == 0
