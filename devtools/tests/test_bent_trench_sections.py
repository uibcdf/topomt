from fractions import Fraction as F

import pytest

from devtools.benchlab import bent_trench_sections as sections
from devtools.reference_validator.model import point


def test_route_trace_splits_inside_a_segment_and_at_an_original_vertex():
    path = [point(p) for p in ((0, 0, 1), (2, 0, 1), (2, 2, 1))]
    rows = sections.trace(path, ((0, F(1)), (1, F(0)), (1, F(1))))
    assert rows is None
    rows = sections.trace(path, ((0, F(1)), (1, F(1))))
    assert rows is not None
    assert [row.signs for row in rows] == [(-1, -1), (1, -1), (1, -1), (1, 1)]
    assert rows[0].end == point((1, 0, 1))
    assert rows[-1].start == point((2, 1, 1))


def test_simultaneous_crossing_requires_a_separate_path_certificate():
    path = [point(p) for p in ((0, 0, 1), (2, 2, 1))]
    assert sections.trace(path, ((0, F(1)), (1, F(1)))) is None


def test_refinement_station_requires_a_unique_intersection():
    one_crossing = [point(p) for p in ((0, 0, 1), (2, 0, 1), (2, 2, 1))]
    assert sections.station(one_crossing, 0, F(1)) == point((1, 0, 1))
    two_crossings = [point(p) for p in ((0, 0, 1), (2, 0, 1), (0, 2, 1))]
    with pytest.raises(ValueError, match='unique'):
        sections.station(two_crossings, 0, F(1))
