"""Test the finite-domain escape certificate and saved lysozyme study."""

import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import lysozyme_escape as study
from devtools.reference_validator.model import Box, Model, point


def test_an_exit_requires_a_free_path_to_a_supporting_face():
    model = Model.from_spheres(
        [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 1)],
        [F(1, 8)] * 5,
        F(1, 8),
        domain=Box(point([0, 0, 0]), point([2, 2, 2])),
    )
    path = [point([F(1, 2)] * 3), point([F(1, 2), F(1, 2), 0])]
    assert study.certify_exit(model, path, [0, 1, 2])['outward_normal'] == [
        '0',
        '0',
        '-4',
    ]
    with pytest.raises(ValueError, match='triangle'):
        study.certify_exit(model, path, [0, 1, 3])
    with pytest.raises(ValueError, match='supporting plane'):
        study.certify_exit(
            model, [point([F(1, 2)] * 3), point([F(2, 3)] * 3)], [1, 2, 3]
        )


def test_a_proof_interval_uses_the_route_and_the_start_at_its_own_scope():
    assert study.escape_interval([1.5, 2.0], [[0.9, 1.0], [1.1, 1.2]]) == [1.1, 2.0]
    with pytest.raises(ArithmeticError, match='fit bound'):
        study.escape_interval([1.0, 1.1], [[1.2, 1.3]])


def test_the_two_escape_intervals_hold_and_fit_is_lost_at_different_radii():
    raw = (study.STUDY / 'escape_v1.json').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == 'd4affa294b83c66c37849fe560b69a077308b7995145c2a35a8d4f5d29998a93'
    )
    row = json.loads(raw)
    bounds = row['independently_bounded']
    assert bounds['A']['escape_interval_A'] == [1.974557, 1.974558]
    assert bounds['B']['escape_interval_A'] == [1.428154, 1.428155]
    assert row['references']['chord']['fit'] == 'overlap'
    assert row['references']['detour']['fit'] == 'free'
    cuts = {c['probe_A']: c['points'] for c in row['cuts']}
    assert [s['opening_ids'] for s in cuts[1.4]] == [[15], [15]]
    assert [s['access'] for s in cuts[1.4281]] == ['open', 'open']
    assert [s['access'] for s in cuts[1.4282]] == ['open', 'excluded']
    assert [s['access'] for s in cuts[1.9745]] == ['open', 'excluded']
    assert [s['access'] for s in cuts[1.9746]] == ['excluded', 'excluded']
