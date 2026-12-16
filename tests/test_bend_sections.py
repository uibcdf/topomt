"""Compare two transverse constructions on a curved route with a separate pocket."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import bend_section_reference as reference
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate


def _source():
    box = Box(point([-1] * 3), point([1] * 3))
    return Model.from_spheres([(0, 0, 0)], [1], 0, domain=box)


def test_certified_slices_can_split_one_volume_into_four_pieces():
    model = _source()
    solver = reference.CellSections(model, topology_certificate(model))
    stations = [point([x, y, 0]) for x in (-1, 1) for y in (-1, 1)]
    cut = solver.cut(point([0, 0, 0]), (0, 0, 1))
    assert len(cut.parts) == 4
    assert {part['region'] for part in cut.parts} == {'REG-1'}
    assert [part['openings'] for part in cut.parts] == [['PATCH-1']] * 4
    assert len({cut.locate(p) for p in stations}) == 4
    for p in (point([0, 0, 0]), point([0, 1, 0]), point([1, 1, 1]), point([2, 0, 0])):
        with pytest.raises(ValueError):
            cut.locate(p)
    above = solver.cut(point([0, 0, F(1, 2**24)]), (0, 0, 1))
    assert len(above.parts) == 1
    with pytest.raises(ValueError):
        solver.cut(stations[0], (0, 0, 0))


def test_coincident_bisector_does_not_duplicate_a_patch():
    box = Box(point([-1] * 3), point([1] * 3))
    model = Model.from_spheres([(0, 0, -0.5), (0, 0, 0.5)], [0.75, 0.75], 0, domain=box)
    solver = reference.CellSections(model, topology_certificate(model))
    p = point([0.75, 0, 0])
    cut = solver.cut(p, (0, 0, -1))
    assert len(cut.parts) == 1 and cut.locate(p) == 0
    assert cut.parts[0]['openings'] == ['PATCH-1']
    assert cut.parts == solver.cut(p, (0, 0, 1)).parts


def test_certification_rejects_an_unchecked_vertex():
    model = _source()
    proof = topology_certificate(model)
    proof['cells'][0]['vertices'].pop()
    with pytest.raises(ValueError):
        reference.CellSections(model, proof)
