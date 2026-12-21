"""Recover the azimuth and lean jointly from native wall support."""

import gzip
import json
from collections import Counter

import pytest

from devtools.benchlab import spatial_separator as study
from devtools.benchlab.surface_pass import _read
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_spatial_search_contains_the_independent_planes(backend):
    result = study.observe(study.read_reference(), backend=backend)
    for name, offset, yaw, lean in (
        ('mixed', '3/32', '1/4', '1/8'),
        ('reserved', '7/64', '-1/8', '-1/8'),
        ('yawed', '3/32', '1/4', '0'),
        ('inclined', '3/32', '0', '1/8'),
    ):
        assert result[name]['status'] == 'resolved'
        (found,) = result[name]['selected']
        assert (found['x_at_zero_nm'], found['yaw'], found['lean']) == (
            offset,
            yaw,
            lean,
        )
        assert found['support_atoms'] == [5, 6, 7, 17]
    for name, side in (('mixed', 0), ('reserved', 1)):
        sample = result[name]['diagnostic']
        assert sample['height_nm'] == '313/1024'
        assert sample['gap_pieces'] == [sample['endpoint_pieces'][side]]
        assert sample['through_gap_indices'] == []
        assert not sample['connected']


def test_spatial_search_replays_the_reference_and_frozen_evidence():
    ref = study.read_reference()
    assert study.reference() == ref
    assert all(
        not row['diagnostic_slab']['connected'] for row in ref['models'].values()
    )
    raw = _read(
        'spatial_separator_observations_v1.json.gz',
        '2f597d50a02c3874b294480fce9636b43ccce1a66b57083ca96cab8f27f82c98',
    )
    saved = json.loads(gzip.decompress(raw))
    assert Counter(p['status'] for p in saved['mixed']['proposals']) == {
        'open_at_base': 27,
        'outside_footprint': 13,
        'verified': 1,
    }
    assert Counter(p['status'] for p in saved['reserved']['proposals']) == {
        'open_at_base': 28,
        'outside_footprint': 9,
        'verified': 1,
    }
