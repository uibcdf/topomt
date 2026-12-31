"""Check continuous crease sections before interpreting a folded aperture."""

import json
from fractions import Fraction as F

import pytest

from devtools.benchlab.fold_sections import FRAMES, inward, measure, side_wall, study
from devtools.reference_validator.model import Box, Model, point


def test_projection_is_independent_of_which_endpoint_is_first():
    p, center = point((0, 1, 1)), point((6, 0, 0))
    assert inward(p, center, point((2, 0, 0))) == point((0, -1, -1))
    assert inward(p, center, point((-2, 0, 0))) == point((0, -1, -1))
    with pytest.raises(ValueError):
        inward(p, center, point((0, 0, 0)))


def test_strip_with_escape_instead_of_a_floor_keeps_unknown_depth():
    a, b = point((-2, 0, 0)), point((2, 0, 0))
    box = Box(point((-2, -1, -2)), point((2, 1, 0)))
    model = Model.from_spheres([a, b], [F(1)] * 2, F(0), domain=box)
    p = point((0, 0, 0))
    chord = [point((0, F(-1, 8), 0)), point((0, F(1, 8), 0))]
    data = measure(model, a, b, p, chord, point((0, 0, -1)))
    assert data['status'] == 'unresolved_depth'
    assert list(map(F, data['boundary_width_nm'])) == [2, 2]
    with pytest.raises(ValueError):
        measure(model, a, b, a, chord, point((0, 0, -1)))


def test_side_wall_distinguishes_a_tie_from_a_free_hull_exit():
    box = Box(point((-5, -5, -5)), point((5, 5, 5)))
    model = Model.from_spheres(
        [(3, 1, 0), (3, -1, 0), (4, 0, 0)], [1, 1, 1], F(0), domain=box
    )
    p = point((0, 0, 0))
    assert side_wall(model, p, point((-2, 0, 0))) is None
    hit = side_wall(model, p, point((2, 0, 0)))
    assert hit['candidates'] == [0, 1, 2]
    assert list(map(F, hit['distance_nm'])) == [3, 3]


def test_both_fold_sections_follow_their_original_opening():
    result = study()
    assert [item['edge_atoms'] for item in result['sections']] == [
        [143, 207],
        [199, 207],
    ]
    support = set(result['support_atom_indices'])
    wall = set(result['wall_atom_indices'])
    assert wall - support == {136, 166, 167}
    assert support - wall == {206}
    assert wall == set(result['contactable_atom_indices'])
    for row in result['sections']:
        assert row['closed_at_larger_probe']
        assert row['status'] == 'measured'
        assert row['public_status'] == 'measured'
        for side in row['side_walls']:
            (atom,) = side['candidates']
            assert atom in result['wall_atom_indices']
            assert atom in result['contactable_atom_indices']
            assert atom not in row['edge_atoms']
        assert F(row['swept_power_lower_nm2']) > 0
        assert F(row['depth_nm'][0]) > F(row['inset_nm'][1]) > 0
        for field in ('boundary_width_nm', 'width_at_inset_nm'):
            lo, hi = map(F, row[field])
            assert 0 < lo <= hi < lo + F(1, 10**12)
    assert result == json.loads(FRAMES.with_name('fold_sections_v1.json').read_text())
