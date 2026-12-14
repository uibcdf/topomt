"""Check a fixed-end radius certificate without using the path optimizer."""

from dataclasses import replace
from fractions import Fraction as F
from math import nextafter

import pytest

from devtools.benchlab.endpoint_bound import check
from devtools.reference_validator.model import Atom, Box, Model, point


def _case():
    atoms = (Atom(5, point((0, 1, 0)), F(1, 2)), Atom(8, point((2, 1, 0)), F(1, 2)))
    m = Model(atoms, F(1, 4), Box(point((-3,) * 3), point((3,) * 3)), '0' * 64)
    return m, [point((x, 0, 0)) for x in (0, 1, 3)]


def test_an_exact_limit_at_an_endpoint_can_also_be_reached_inside():
    model, path = _case()
    proof = check(model, path, (path[0], path[-1]), 5)
    assert proof['bound_nm'] == ['1/2'] * 2
    assert F(proof['first_excluded_nm']) == F(1, 2)
    assert F(proof['last_clear_nm']) == F(nextafter(0.5, 0))
    assert proof['segments'] == 2 and proof['atom_checks'] == 4


def test_reject_a_closer_interior_atom_even_for_tiny_exact_change():
    model, path = _case()
    other = replace(model.atoms[1], center=point((2, 1 - F(1, 2**180), 0)))
    with pytest.raises(ValueError, match='interior'):
        check(
            replace(model, atoms=(model.atoms[0], other)), path, (path[0], path[-1]), 5
        )


def test_do_not_certify_different_terminals_models_or_domains():
    model, path = _case()
    ends = path[0], path[-1]
    with pytest.raises(ValueError, match='endpoints'):
        check(model, path, ends[::-1], 5)
    with pytest.raises(ValueError, match='hull'):
        check(model, [ends[0], point((1, -4, 0)), ends[1]], ends, 5)
    with pytest.raises(ValueError, match='uniform'):
        check(
            replace(
                model, atoms=(model.atoms[0], replace(model.atoms[1], radius=F(2, 5)))
            ),
            path,
            ends,
            5,
        )
    with pytest.raises(ValueError, match='endpoint'):
        check(model, path, ends, 8)
