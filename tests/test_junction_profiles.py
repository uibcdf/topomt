from fractions import Fraction as F
from math import pi

import pytest

from devtools.benchlab.junction_profiles import free_volume_partition
from devtools.reference_validator.model import Atom, Model, Tetrahedron, point


def _octant():
    corners = [point(p) for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))]
    atoms = [Atom(i, p, F(1, 4) if i == 0 else F(0)) for i, p in enumerate(corners)]
    atoms.append(Atom(4, point((F(1, 2), F(1, 2), 0)), F(0)))
    return Model(tuple(atoms), F(0), Tetrahedron(tuple(corners)), '0' * 64)


def test_octant_free_volume_is_conserved_under_subdivision():
    model = _octant()
    whole, regions = free_volume_partition(model, {11: (0, 1, 4, 3), 12: (0, 4, 2, 3)})
    reference = (1 - pi / 64) / 6
    assert float(whole.lower) == pytest.approx(reference, abs=1e-14)
    assert float(whole.upper - whole.lower) < 1e-12
    assert all(
        float(v.lower) == pytest.approx(reference / 2, abs=1e-14)
        for v in regions.values()
    )
    a, b = regions.values()
    assert max((a + b).lower, whole.lower) <= min((a + b).upper, whole.upper)


def test_overlapping_or_missing_free_carriers_cannot_report_a_profile():
    with pytest.raises(ValueError, match='overlap'):
        free_volume_partition(_octant(), {1: (0, 1, 2, 3), 2: (0, 1, 4, 3)})
    with pytest.raises(ValueError, match='whole'):
        free_volume_partition(_octant(), {1: (0, 1, 4, 3)})
