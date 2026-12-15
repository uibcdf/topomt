"""Continuum escape controls, including a trap missed by an unsafe cover."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, read_reference
from devtools.benchlab.escape_cover import _bounds, escape_cover
from devtools.reference_validator.model import Atom, Box, Model, point


def _model(centers, probe):
    atoms = tuple(Atom(i, point(p), F(1)) for i, p in enumerate(centers))
    box = Box(point([-1] * 3), point([2] * 3))
    return Model(atoms, probe, box, '0' * 64).with_center_hull()


def test_box_bounds_include_the_far_corner_and_every_possible_nearest_tie():
    # The first site is inside the box, close to only one end. The next
    # two sites tie with it at the far end. Keep both even on equality.
    box = ((0, 8), (-1, 1), (-2, 2))
    sites = [(1, 0, 0), (15, 2, 4), (15, -2, -4), (30, 0, 0)]
    bound, kept = _bounds(box, sites)
    assert bound == 54
    assert kept == sites[:3]
    for p in product(*(range(a, b + 1) for a, b in box)):
        distances = {
            s: sum((x - y) ** 2 for x, y in zip(p, s, strict=True)) for s in sites
        }
        nearest = min(distances.values())
        assert nearest <= bound
        assert all(s in kept for s, d in distances.items() if d == nearest)


def test_a_free_center_surrounded_by_four_equal_nearest_sites_is_not_pruned():
    # Circumradius sqrt(3), face covering radius sqrt(8/3). Contact is excluded.
    model = _model([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], F(7, 10))
    result = escape_cover(model, levels=5)
    assert result['status'] == 'unresolved'
    assert result['unresolved'] >= 8  # Center belongs to all eight closed octants.
    assert escape_cover(replace(model, probe=F(1)))['status'] == 'no_trapping'


def test_full_cover_requires_exhaustion_and_is_independent_of_site_order():
    # The only equidistant point (1,1,1) is beyond the inclined face.
    model = _model([(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2)], F(1, 10))
    result = escape_cover(model)
    assert result['status'] == 'no_trapping'
    shuffled = _model([a.center for a in reversed(model.atoms)], model.probe)
    assert result == escape_cover(shuffled)
    assert escape_cover(model, budget=1)['status'] == 'unresolved'
    assert escape_cover(model, levels=0)['status'] == 'unresolved'
    mixed = (replace(model.atoms[0], radius=F(2)), *model.atoms[1:])
    with pytest.raises(ValueError, match='uniform'):
        escape_cover(replace(model, atoms=mixed))
    with pytest.raises(ValueError, match='hull'):
        escape_cover(replace(model, domain=Box(point([-1] * 3), point([2] * 3))))


@pytest.mark.parametrize('case', ['blind_well_d6_r6', 'surface_groove'])
def test_all_habitable_positions_have_an_exit_above_the_lower_probe(case):
    receipt = read_reference(case)
    model = catalog_hull_model(PDBS[case], receipt, receipt['profiles'][0])
    assert model.probe == F(1.4 / 10)
    result = escape_cover(model)
    assert result['status'] == 'no_trapping'
    assert result['unresolved'] == 0
    leaves = sum(result[k] for k in ['covered', 'too_few_sites', 'separated'])
    assert 8 * leaves == 7 * result['boxes'] + 1
