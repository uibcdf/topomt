"""Check what can be certified between successive chamber area samples."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import window_localization as study
from devtools.benchlab import window_transition as previous
from devtools.reference_validator.model import Atom, Box, Model, point


def _spheres(*centers):
    atoms = tuple(Atom(i, point(xyz), F(1, 64)) for i, xyz in enumerate(centers))
    return Model(atoms, F(1, 64), Box(point((-1,) * 3), point((1,) * 3)), '0' * 64)


def test_minimum_between_two_atom_planes_stays_inside_a_proper_interval():
    model = _spheres((0, -F(1, 16), 0), (F(1, 32), F(1, 16), 0))
    result = study.localize(model, (F(), F(1, 32)))
    assert result['position_nm'] is None
    (span,) = result['possible_nm']
    a, b = map(F, span)
    assert 0 < a <= F(1, 64) <= b < F(1, 32)


def test_two_tied_minima_in_a_single_interval_survive_separately():
    model = _spheres((-F(1, 16), 0, 0), (F(1, 16), 0, 0))
    result = study.localize(model, (-F(1, 8), F(1, 8)))
    assert result['possible_nm'] == [['-1/16', '-1/16'], ['1/16', '1/16']]
    assert result['position_nm'] is None


@pytest.mark.parametrize('center', [(0, 1, 0), (0, F(5, 32), 0)])
def test_a_flat_or_tangent_profile_cannot_produce_a_strict_witness(center):
    result = study.localize(_spheres(center), (-F(1, 8), F(1, 8)))
    assert result['possible_nm'] == [['-1/8', '1/8']]
    assert result['position_nm'] is None


def test_a_clipped_endpoint_is_never_promoted_to_an_interior_minimum():
    result = study.localize(_spheres((0, 0, 0)), (F(), F(1, 16)))
    assert result['position_nm'] is None
    assert F(result['possible_nm'][0][0]) == 0


def test_only_a_visible_arc_can_certify_a_unique_interior_position():
    x = F(1, 39)
    result = study.localize(_spheres((x, 0, 0)), (-F(1, 8), F(1, 8)))
    assert result['position_nm'] == str(x)
    assert result['possible_nm'] == [[str(x), str(x)]]
    assert result['witness']['source_id'] == 0
    assert F(result['witness']['point_nm'][0]) == x
    hidden = study.localize(_spheres((x, 0, 0), (x, 0, 0)), (F(), F(1, 16)))
    assert hidden['position_nm'] is None
    assert any(F(a) <= x <= F(b) for a, b in hidden['possible_nm'])


def test_symmetric_tie_is_localized_on_the_entire_closed_span():
    models, _ = previous.holdouts()
    left, right = F(39, 32), F(41, 32)
    for model in models.values():
        result = study.localize(model, (left, right))
        assert result['position_nm'] == '5/4'
        assert result['possible_nm'] == [['5/4', '5/4']]


def test_reversed_or_empty_brackets_are_rejected():
    model = _spheres((0, 0, 0))
    for x in (F(), F(1, 8)):
        with pytest.raises(ValueError, match='interval'):
            study.localize(model, (x, F()))


def test_high_pair_divides_the_complete_leg_even_when_both_samples_tie():
    x = list(map(F, range(7)))
    bounds = [(F(n), F(n)) for n in (2, 1, 5, 5, 2, 4, 1)]
    assert study.dividers(x, bounds) == [F(), F(5, 2), F(5), F(6)]


def test_phase_changes_only_interior_stations_and_preserves_both_endpoints():
    a, b = F(3, 16), F(33, 16)
    for phase in study.PHASES:
        x = study.stations(a, b, phase)
        assert x[0] == a and x[-1] == b
        assert x[1] == a + (phase or 1) * F(1, 16)
        assert x == sorted(set(x))
    with pytest.raises(ValueError, match='phase'):
        study.stations(a, b, F(1))


def test_the_locator_covers_a_shifted_arm_from_end_to_end():
    models, paths = previous.holdouts()
    profile = study.locate_arm(models['contracting'], paths['turned'][1][0], F(1, 2))
    brackets = [item['bracket_nm'] for item in profile]
    assert brackets[0][0] == '3/16' and brackets[-1][1] == '33/16'
    assert [b for _, b in brackets[:-1]] == [a for a, _ in brackets[1:]]
    assert '5/4' in [item['position_nm'] for item in profile]
