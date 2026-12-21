"""Retain both physical separators when their supports are tied."""

import gzip
import json
from collections import Counter

import pytest

from devtools.benchlab import paired_overhang as study
from devtools.benchlab.surface_pass import _read
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_paired_overhang_preserves_tie(backend):
    reference = study.read_reference()
    result = study.observe(reference, backend=backend)
    search = result['selection']
    assert search['status'] == 'ambiguous'
    assert [r['normal'] for r in search['selected']] == [[1, 0], [1, 0]]
    assert [r['offset_nm'] for r in search['selected']] == ['-1/4', '1/4']
    west, east = [r['closures'] for r in search['selected']]
    assert len(west) == 1
    assert west == east
    assert [r['witness_regions'] for r in result['sections']] == [3, 1, 3, 1, 1]
    assert all(reference['capped_at_closure']['connected'].values())


def test_paired_overhang_reference_and_frozen_search():
    assert study.reference() == study.read_reference()
    raw = _read(
        'paired_overhang_observations_v1.json.gz',
        '631ef4927fbc3690a27d2bd523fe9d70c66a4ed9579fd2c6ad2945f2062a13b9',
    )
    saved = json.loads(gzip.decompress(raw))
    assert Counter(row['status'] for row in saved['selection']['proposals']) == {
        'no_reclosure': 31,
        'verified': 2,
    }
