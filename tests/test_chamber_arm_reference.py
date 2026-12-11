import gzip
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.chamber_arm_reference import SHORT, _decide, _segment_relation
from devtools.benchlab.chamber_boundary_area import area_bounds, area_bounds_over_slab
from devtools.benchlab.chamber_boundary_sections import _rectangle
from devtools.reference_validator.model import Atom, Box, Model, point


def test_section_area_over_slab_contains_the_sampled_section_bounds():
    domain = Box(point((-2, -2, -2)), point((2, 2, 2)))
    atom = Atom(0, point((0, 0, 0)), F(1, 2))
    source = Model((atom,), F(1, 2), domain, '0' * 64)
    a, b = F(1, 4), F(3, 4)
    lo, hi = area_bounds_over_slab(source, 0, (a, b), F(1), depth=7)
    for position in (a, (a + b) / 2, b):
        section = _rectangle(0, position, F(1), F(1))
        p, q = area_bounds(source, section, depth=7)
        assert lo <= p <= q <= hi
    assert area_bounds_over_slab(source, 0, (a, a), F(1), depth=7) == area_bounds(
        source, _rectangle(0, a, F(1), F(1)), depth=7
    )


def test_terminal_stability_distinguishes_trend_and_retains_uncertainty():
    mean = (F(1), F(1))
    assert _segment_relation((F(4, 5), F(4, 5)), (F(6, 5), F(6, 5)), mean) == 'widening'
    assert (
        _segment_relation((F(6, 5), F(6, 5)), (F(4, 5), F(4, 5)), mean) == 'narrowing'
    )
    assert (
        _segment_relation((F(19, 20), F(19, 20)), (F(21, 20), F(21, 20)), mean)
        == 'stable'
    )
    assert _segment_relation((F(9, 10), F(1)), (F(1), F(11, 10)), mean) == 'unresolved'


def test_an_uncertain_first_area_is_not_skipped_to_choose_a_later_neck():
    assert _decide(['wider_than_arm', 'at_most_arm_width']) == {
        'status': 'selected',
        'index': 1,
    }
    assert _decide(['overlapping_bounds', 'at_most_arm_width']) == {
        'status': 'overlapping_area',
        'index': None,
    }


def test_frozen_comparison_exposes_both_the_taper_error_and_the_serial_abstention():
    raw = (SHORT / 'evaluation_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '580b9aea55cacc9331a0669584ad30725838656b005fe640784971e1ead38f26'
    )
    report = json.loads(gzip.decompress(raw))
    measure_raw = (SHORT / 'measurements_v1.json.gz').read_bytes()
    assert sha256(measure_raw).hexdigest() == report['measurements_sha256']
    measured = json.loads(gzip.decompress(measure_raw))
    positions = (SHORT / 'locations_v1.json.gz').read_bytes()
    assert sha256(positions).hexdigest() == measured['locations_sha256']
    cases = report['cases']
    phases = [p for case in cases.values() for p in case['phases'].values()]
    assert Counter(p['without_stability'] for p in phases) == {
        'matched': 15,
        'misplaced': 3,
    }
    assert Counter(p['with_stability'] for p in phases) == {
        'matched': 12,
        'unresolved': 6,
    }
    assert all(
        p['without_stability'] == 'misplaced' for p in cases['taper']['phases'].values()
    )
    assert all(
        p['with_stability'] == 'unresolved' for p in cases['serial']['phases'].values()
    )
    for name, regions in (('short', 43), ('taper', 57)):
        reference = cases[name]['geometry']
        assert reference['qualified_geometry'] and reference['native_agrees']
        assert reference['east_window']['distance_nm'] == '1/4'
        assert reference['dfnd']['region_count'] == regions
    short = measured['cases']['short']
    terminal = short['terminal'][short['phases']['0']['terminal_key']]
    assert terminal['length_nm'] == '63/512'
    assert terminal['shortened'] and terminal['stability'] == 'stable'
