"""Check basin witnesses with unrelated transverse coordinates."""

import gzip
import json
from collections import Counter

import pytest

from devtools.benchlab import oblique_anchor_transfer as study
from devtools.benchlab.surface_pass import _read
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_held_out_basin_anchors(backend):
    result = study.observe(study.read_reference(), backend=backend)
    for name in ('rising_pair', 'falling_pair'):
        (selected,) = result[name]['selection']['selected']
        assert selected['normal'] == [4, 1]
        assert selected['offset_nm'] == '3/8'
        assert len(selected['closures']) == 1
        assert [r['connected'] for r in result[name]['sections']] == [
            False,
            True,
            False,
            True,
            True,
        ]
    same = result['same_basin']
    assert same['selection']['status'] == 'unresolved'
    assert same['selection']['selected'] == []
    assert all(r['connected'] for r in same['sections'])
    for name, expected in (
        ('rising_pair', [21, 5]),
        ('falling_pair', [17, -4]),
        ('same_basin', [0, 1]),
    ):
        (bisector,) = [
            row
            for row in result[name]['selection']['proposals']
            if 'anchor_bisector' in row['origins']
        ]
        assert bisector['normal'] == expected


def test_anchor_reference_and_frozen_search():
    ref = study.read_reference()
    assert study.reference() == ref
    assert all(ref['capped_at_closure']['connected'].values())
    raw = _read(
        'oblique_anchor_observations_v1.json.gz',
        '691419234a83874de2ff5e7719ccddbf9254b6108315f672ee43f2f9e44aeb1c',
    )
    saved = json.loads(gzip.decompress(raw))
    for name, counts in (
        ('rising_pair', {'no_reclosure': 32, 'unresolved': 2, 'verified': 1}),
        ('falling_pair', {'no_reclosure': 30, 'unresolved': 2, 'verified': 1}),
        ('same_basin', {'no_reclosure': 3}),
    ):
        assert (
            Counter(row['status'] for row in saved[name]['selection']['proposals'])
            == counts
        )
