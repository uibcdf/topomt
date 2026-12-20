"""Check saddle localization on a wall with noncoplanar centers."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import raised_wall_pass as study
from topomt.dfnd import available_dfnd_backends


def test_prediction_on_raised_floor_matches_the_independent_circle_formula():
    model, src = study.fixture()
    row = study.find_pass(model, src['search_nm'], src['max_bracket_width_nm'])
    ref = study.circle_reference(model, src)
    lo, hi = map(F, row['height_bracket_nm'])
    assert hi - lo <= src['max_bracket_width_nm']
    assert lo < F(ref['north']['xyz_nm'][2][0]) <= F(ref['north']['xyz_nm'][2][1]) < hi
    assert row['candidate']['atoms'] == [6, 7]
    assert row['bridge']['below_clear'] is False
    assert row['bridge']['above_clear'] is True
    large, small = row['lower_slice_areas_nm2'][1:3]
    assert F(large[0]) > F(small[1])


def test_height_search_requires_clearance_from_the_roof():
    model, src = study.fixture()
    with pytest.raises(ValueError, match='monotone window'):
        study.find_pass(
            model, (src['search_nm'][0], F(7, 10)), src['max_bracket_width_nm']
        )


def test_frozen_caps_and_bridge_retain_the_independent_pass():
    ref = study.read_reference()
    assert study.reference() == ref
    raw = (study.base.CASE / 'raised_wall_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        'f51ea6fed4b33e8e91a5d7877c7593ad0ea80985db40b5a74ed5946d67c2dc02'
    )
    row = json.loads(gzip.decompress(raw))
    assert row['prediction']['candidate']['atoms'] == ref['circles']['north']['atoms']
    assert [r['patches'] for r in row['sections']] == ref['patch_counts']


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_graph_and_sections_recover_the_exposed_positive_wall_pass(backend):
    ref = study.read_reference()
    row = study.observe(ref, backend=backend)
    assert row['full_inventory'] == [1, 1]
    assert row['wall_support']['regions_by_atom'].keys() == {6, 7}
    assert [r['patches'] for r in row['sections']] == [0, 1, 2]
