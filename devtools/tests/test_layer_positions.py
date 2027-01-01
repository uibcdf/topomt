"""Check independent spatial questions before looking at the network."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import layer_positions as positions
from devtools.benchlab.layer_reference import source


def test_full_septum_tile_cover_requires_all_perturbed_sites():
    model = source('two_chambers_septum')
    proof = positions.septum(model)
    assert len(proof['indices']) == 49
    assert F(proof['cover_squared_nm2']) < (model.atoms[0].radius + model.probe) ** 2
    missing = proof['indices'][0]
    with pytest.raises(ValueError):
        positions.septum(
            replace(
                model, atoms=tuple(a for a in model.atoms if a.source_id != missing)
            )
        )
    with pytest.raises(ValueError):
        positions.septum(replace(model, probe=F(0)))


def test_packing_controls_bracket_the_small_void_and_recheck_the_looser_sample():
    assert positions.PROBES['packed_blob_dense'] == (1.4, 1.402)
    assert positions.PROBES['pathological_packed_blob_loose'] == (1.4, 2.0)


@pytest.mark.parametrize(
    'case, expected',
    [
        ('onion_shells_3', [True, True, True, False, False]),
        ('pathological_star_void', [False, True, False, False, False, False, False]),
        ('two_chambers_septum', [True, False, True]),
        ('swiss_cheese_sparse', [True] * 27),
        ('packed_blob_dense', [False, False]),
        ('pathological_packed_blob_loose', [False, True]),
    ],
)
def test_all_atom_fit_and_hull_are_distinct_questions(case, expected):
    model = source(case)
    records = positions.landmarks(case, model)
    assert [r['free_in_space'] for r in records] == expected
    assert len({tuple(r['position_nm']) for r in records}) == len(expected)
    assert all(r['nearest_sites'] for r in records)
    assert positions.PROBES[case][0] == 1.4
