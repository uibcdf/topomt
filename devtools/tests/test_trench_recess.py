"""Verify the reserved geometry before examining any DFND output."""

from fractions import Fraction as F
from itertools import pairwise

import pytest

from devtools.benchlab import trench_recess as study
from devtools.reference_validator.model import Box
from devtools.reference_validator.power_contracts import PowerLimits
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free


@pytest.mark.parametrize(
    'case,count',
    [('terminal', 185), ('lateral', 233), ('larger_terminal', 255), ('paired', 232)],
)
def test_reserved_inventory_and_exact_contact(case, count):
    h = study.PITCH
    initial = None
    for r in study.PROBES:
        model = study.fixture(case, r)
        assert isinstance(model.domain, Box)
        centers = [a.center for a in model.atoms]
        assert len(centers) == count <= PowerLimits().max_atoms
        assert centers == sorted(set(centers))
        assert set(model.domain.vertices) <= set(centers)
        if initial is None:
            initial = model.atoms
        assert model.atoms == initial
        course = [(i * h, F(0), -h / 2) for i in (-2, 0, 2)]
        assert all(segment_is_free(model, a, b) for a, b in pairwise(course))
        assert all(segment_is_free(model, p, (p[0], p[1], F(0))) for p in course)
        routes = study.approaches(case)
        assert len(routes) == (2 if case == 'paired' else 1)
        for route in routes:
            assert route[0] == course[1]
            assert point_is_free(model, route[-1])
            segments = [segment_is_free(model, a, b) for a, b in pairwise(route)]
            assert all(segments) == (r < h / 2)
            neck = route[2]
            d2 = min(
                sum((a - b) ** 2 for a, b in zip(neck, p, strict=True)) for p in centers
            )
            assert d2 == h**2
            assert point_is_free(model, neck) == (r < h / 2)
            axis = 0 if case != 'lateral' else 1
            # On this plane the only absent site is the central vacancy.
            other = [i for i in range(3) if i != axis]
            size = 1
            for i in other:
                size *= int((model.domain.upper[i] - model.domain.lower[i]) / h) + 1
            assert neck not in centers
            assert sum(c[axis] == neck[axis] for c in centers) == size - 1
            if case == 'paired':
                assert {(-x, y, z) for x, y, z in centers} == set(centers)


def test_terminal_and_lateral_branches_have_the_same_length_beyond_the_neck():
    for case in ('terminal', 'lateral'):
        (route,) = study.approaches(case)
        assert (
            sum(abs(x - y) for x, y in zip(route[2], route[3], strict=True))
            == F(3, 2) * study.PITCH
        )
    with pytest.raises(ValueError):
        study.fixture('terminal', F(0))
    with pytest.raises(ValueError):
        study.approaches('unknown')
