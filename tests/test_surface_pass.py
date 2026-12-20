"""Keep the surface apertures separate from full-volume connectivity."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import surface_pass as study
from topomt.dfnd import available_dfnd_backends


def test_wall_pass_and_shorter_interior_polyline_have_independent_bounds():
    row = study.reference()
    assert row == study.read_reference()
    assert row['cap_sections'] == {'closed': 0, 'open': 2, 'full': 1}
    assert set(row['routes']) == {'north', 'south', 'bypass'}
    bypass = row['routes']['bypass']
    assert F(bypass['length_nm'][1]) < F(row['capped_length_lower_nm'])
    assert bypass['cap_patch'] is None
    assert {row['routes'][k]['cap_patch'] for k in ('north', 'south')} == {
        'north',
        'south',
    }


def test_saved_tied_wall_passes_and_bypass_share_a_depth_plateau():
    raw = (study.CASE / 'observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        'e5c91b03ff10757797523872e1e0efc1d2c47d5ffe59e9c8f6d60da9b7522452'
    )
    saved = json.loads(gzip.decompress(raw))
    tree = saved['depth_tree']
    assert tree['endpoint_depths'] == [[1], [1]]
    assert tree['first_common_level'] == 0
    assert tree['first_common_group']['event'] == 'merge'
    crossings = set()
    for row in saved['traces'].values():
        points = row['metrics']['points_nm']
        index = next(i for i, p in enumerate(points) if F(p[0]) == 0)
        crossings.update(row['segments'][index][0]['regions'])
    assert crossings == {0, 1, 10, 11}
    assert any(
        crossings <= set(plateau['region_ids'])
        for plateau in tree['first_common_group']['plateaus']
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_both_wall_passes_and_the_bypass_belong_to_one_finite_dfn(backend):
    record = study.read_reference()
    row = study.observe(record, backend=backend)
    assert row['inventory'] == record['inventory'] == [1, 1]
    assert row['graph_route']['status'] == 'connected'
    assert [
        row['sections'][key]['aperture_count'] for key in ('closed', 'open', 'full')
    ] == [
        0,
        2,
        1,
    ]
    assert {item['component'] for item in row['traces'].values()} == {1}
    supports = row['wall_support']
    assert {p['atom'] for p in supports.values()} == {1, 5, 6, 7, 11}
    for sample in supports.values():
        assert sample['regions']
