"""Keep route-local dry volume bounds consistent with exact prior placements."""

import gzip
import json
from fractions import Fraction as F

import pytest

from devtools.benchlab.local_exit_reference import ARTIFACTS
from devtools.benchlab.slab_past_beach import _intersect_witnesses
from topomt.dfnd._sweep import _sum_bounds


def test_prior_certificates_tighten_a_cell_bound_without_counting_overlaps():
    bounds = {2: (F(1, 8), F(1, 2)), 3: (F(0), F(1, 4)), 4: (F(0), F(0))}
    result = _intersect_witnesses(bounds, {2: F(1, 4), 3: F(1, 16)})
    assert result == {2: (F(1, 4), F(1, 2)), 3: (F(1, 16), F(1, 4)), 4: (F(0), F(0))}
    assert _sum_bounds(result.values()) == (F(5, 16), F(3, 4))


def test_prior_certificate_above_upper_bound_or_outside_partition_is_detected():
    with pytest.raises(ArithmeticError, match='exceeds'):
        _intersect_witnesses({0: (F(0), F(1, 8))}, {0: F(1, 4)})
    with pytest.raises(ArithmeticError, match='outside'):
        _intersect_witnesses({0: (F(0), F(1, 8))}, {1: F(1, 4)})


def test_frozen_sweep_retains_every_dry_cell_and_counts_shoreless_placements_once():
    receipt = json.loads(
        gzip.decompress((ARTIFACTS / 'slab_past_beach_v1.json.gz').read_bytes())
    )
    for name, count, reached in (
        ('straight_tube_narrow_dense', 402, {'403'}),
        ('crossing_wide', 184, {'45', '103'}),
    ):
        row = receipt['cases'][name]
        cells = row['cells']
        assert len(cells) == count
        swept = {i: tuple(map(F, v['swept_nm3'])) for i, v in cells.items()}
        assert _sum_bounds(swept.values()) == tuple(map(F, row['swept_nm3']))
        assert _sum_bounds(
            v for i, v in swept.items() if not cells[i]['shore_ids']
        ) == tuple(map(F, row['without_shore_nm3']))
        assert not row['undecided']
        assert {
            i
            for i, cell in cells.items()
            if cell['reach'] == 'reached' and not cell['shore_ids']
        } == reached
        assert row['shoreless_witnesses'].keys() == reached
        assert all(
            F(witness['lower_nm3']) <= swept[i][0]
            for i, witness in row['shoreless_witnesses'].items()
        )
