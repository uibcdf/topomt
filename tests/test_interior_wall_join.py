"""Distinguish a certified wall separation from an interior wet join."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import interior_wall_join as study
from topomt.dfnd import available_dfnd_backends


def test_detached_banks_keep_the_basin_landmarks_and_exact_gap():
    model, original, settings = study.fixture()
    row = study.geometry(model, original, settings)
    assert row['plane_margin_nm'] == '1/16'
    assert row['section_area_nm2'] == '3/8'
    assert row['basins_xy_nm'] == [['-5/8', '0'], ['5/8', '0']]
    predicted = study.banks(model, {a.source_id for a in model.atoms})
    assert [b['xy_nm'] for b in predicted] == row['basins_xy_nm']


def test_wall_layer_dilation_reports_separation_and_leaves_tangency_unresolved():
    model, _, _ = study.fixture()
    left, right = ({0}, {8})
    assert study.wall_separation(model, left, right, F(0))['status'] == 'separate'
    assert study.wall_separation(model, left, right, F(1, 20))['status'] == 'separate'
    assert study.wall_separation(model, left, right, F(1, 16))['status'] == 'unresolved'
    continuous, _ = study.base.fixture()
    assert study.wall_separation(continuous, {0}, {11}, F(0))['status'] == 'unresolved'


def test_saved_volume_join_matches_graph_depth_of_case_with_wall_passes():
    assert study.reference() == study.read_reference()
    raw = (study.base.CASE / 'interior_only_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '94075e22fbfa47639465b91aacf40d1da47519382dd27f9b3fb3050a7a88aa1c'
    )
    saved = json.loads(gzip.decompress(raw))
    with_passes = json.loads(
        gzip.decompress((study.base.CASE / 'observations_v1.json.gz').read_bytes())
    )
    for key in ('endpoint_depths', 'first_common_level'):
        assert saved['depth_tree'][key] == with_passes['depth_tree'][key]
    assert (
        len(saved['graph_route']['route']['crossings'])
        == len(with_passes['graph_route']['route']['crossings'])
        == 5
    )
    assert saved['section']['area_nm2'] == ['3/8', '3/8']


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_full_native_graph_connects_basins_which_have_no_wall_path(backend):
    row = study.observe(study.read_reference(), backend=backend)
    assert row['inventory'] == [1, 1]
    assert row['graph_route']['status'] == 'connected'
    assert row['section']['patches'] == 1
    assert [item['status'] for item in row['wall_layers']] == [
        'separate',
        'separate',
        'unresolved',
    ]
