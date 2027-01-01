"""Check opposing isolated tetrahedra without assuming their connectivity."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab.layer_positions import check_cage
from devtools.reference_validator.model import Box, Model, point


def example():
    centers = [
        (0, 0, 0),
        (2, 0, 0),
        (1, F('1.75'), 0),
        (1, F('.6'), F('1.6')),
        (1, F('.6'), F('-1.6')),
    ]
    return Model.from_spheres(
        centers, [1] * 5, F('.18'), domain=Box(point((0, 0, -2)), point((2, 2, 2)))
    )


def test_bipyramid_has_two_free_points_separated_by_a_covered_triangle():
    model = example()
    for i, z in enumerate(('0.4', '-0.4')):
        bounds = check_cage(model, [0, 1, 2, 3 + i], ['1', '0.6', z])
        assert len(bounds) == 4
        assert max(bounds) < F('1.18') ** 2


def test_wrong_incidence_or_bad_landmark_cannot_prove_a_barrier():
    model = example()
    ids = [0, 1, 2, 3]
    with pytest.raises(ValueError):
        check_cage(model, ids, ['1', '0.6', '-0.4'])
    with pytest.raises(ValueError):
        check_cage(model, ids, ['1', '0.6', '0'])
    with pytest.raises(ValueError):
        check_cage(replace(model, probe=F(0)), ids, ['1', '0.6', '0.4'])
