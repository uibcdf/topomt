"""Check sub-roof route recovery and support between sampled stations."""

import gzip
import json
from fractions import Fraction as F

import pytest

from devtools.benchlab.interior_groove_course import paired_spans
from devtools.benchlab.partly_covered_groove import CASE
from devtools.reference_validator.model import Box, Model, point


def test_two_walls_have_a_continuous_common_shadow_on_the_course():
    hull = Box(point((0, -4, -1)), point((10, 4, 1)))
    source = Model.from_spheres(
        [(5, -2, 0), (5, 2, 0)], [F(3, 4)] * 2, F(1, 4), domain=hull
    )
    a, b = point((0, 0, 0)), point((10, 0, 0))
    direction = point((0, 3, 0))
    lower, upper = paired_spans(source, a, b, direction)
    # Tangencies count as wall contact at the ends of this interval.
    assert lower[0][0] >= F(2, 5) >= upper[0][0]
    assert lower[0][1] <= F(3, 5) <= upper[0][1]
    assert lower[0][1] - lower[0][0] > F(19, 100)


def test_the_recovered_course_enters_the_missing_roof_span():
    with gzip.open(CASE / 'interior_course_v1.json.gz', 'rt') as stream:
        panel = json.load(stream)
    for opened, covered in zip(panel['open'], panel['covered'], strict=True):
        assert opened['probe_nm'] == covered['probe_nm']
        assert covered['course']['status'] == 'checked'
        assert F(covered['coverage']['new_left_span_nm']) > F(8, 10)
        assert covered['control']['station_reached']
        assert opened['control']['station_direct']
        assert not covered['control']['station_direct']
        assert covered['mouth_route']['public_status'] == 'measured'
        assert F(covered['coverage']['course_x_nm'][0]) < F('-0.8')
        assert covered['coverage']['out_of_hull_transverse_segments'] == 0
        assert covered['coverage']['wall_pair_below_roof_length_nm'] == pytest.approx(
            [0.75, 0.75]
        )
        short, middle, _ = covered['course']['trials']
        assert short['span_fraction'] < 0.5
        assert middle['span_fraction'] >= 0.95
    assert panel['compact']['course']['status'] == 'no_planar_direction'
