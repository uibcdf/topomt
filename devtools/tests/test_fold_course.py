"""Require evidence along a whole inset before describing a fold."""

import json
from fractions import Fraction as F

import pytest

from devtools.benchlab.fold_course import FRAMES, band, study
from devtools.reference_validator.model import Box, Model, point


def test_an_interior_turn_cannot_be_called_monotone_from_its_ends():
    box = Box(point((-4, -4, -4)), point((4, 4, 4)))
    model = Model.from_spheres([(-3, 0, 0), (3, 0, 0)], [2, 2], F(0), domain=box)
    a, b, c = [point((0, t, 0)) for t in (-1, 0, 1)]
    side = point((1, 0, 0))
    assert band(model, a, b, side)['trend'] == 'decreasing'
    assert band(model, b, c, side)['trend'] == 'increasing'
    assert band(model, a, c, side)['trend'] == 'undetermined'
    assert band(model, a, c, point((0, 0, 1))) is None
    with pytest.raises(ValueError):
        band(model, a, a, side)


def test_multiple_walls_retain_uncertainty():
    box = Box(point((-5, -5, -5)), point((5, 5, 5)))
    model = Model.from_spheres(
        [(-3, 0, 0), (3, 0, 1), (3, 0, -1)], [2, 2, 2], F(0), domain=box
    )
    observed = band(model, point((0, -1, 0)), point((0, 0, 0)), point((1, 0, 0)))
    assert observed['candidates'] == [[0], [1, 2]]
    assert observed['trend'] == 'undetermined'


def test_archived_strips():
    result = study()
    assert result == json.loads(FRAMES.with_name('fold_course_v1.json').read_text())
    assert [r['edge_atoms'] for r in result['folds']] == [[143, 207], [199, 207]]
    for row in result['folds']:
        assert len(row['bands']) == 8
        assert row['first_unresolved_quarter'] is None
        for b in row['bands']:
            assert b['trend'] == 'decreasing'
            assert b['candidates'] == row['bands'][0]['candidates']
            assert 0 < F(b['width_nm'][0]) <= F(b['width_nm'][1])
