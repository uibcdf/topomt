"""Recover both plane parameters in the prescribed transverse family."""

import gzip
import json
from collections import Counter

import pytest

from devtools.benchlab import inclined_separator as study
from devtools.benchlab.surface_pass import _read
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_inclined_search_recovers_wall_support(backend):
    result = study.observe(study.read_reference(), backend=backend)
    for name, offset, lean in (
        ('reclosing', '3/32', '1/8'),
        ('overlapping', '3/32', '1/4'),
        ('reserved', '1/8', '-1/8'),
        ('vertical', '3/32', '0'),
    ):
        assert result[name]['status'] == 'resolved'
        (plane,) = result[name]['selected']
        assert (plane['x_at_zero_nm'], plane['lean']) == (offset, lean)
        assert plane['support_atoms'] == [5, 6, 7, 17]
        assert any(s['through_gap_indices'] for s in plane['native_bands'])
    assert result['yawed']['status'] == 'unresolved'
    assert result['yawed']['proposals']
    assert result['yawed']['finite_route']['status'] == 'connected'
    for name, side in (('overlapping', 0), ('reserved', 1)):
        isolated = [
            band
            for band in result[name]['selected'][0]['native_bands']
            if band['gap_pieces'] and not band['through_gap_indices']
        ]
        assert len(isolated) == 1
        assert isolated[0]['gap_pieces'] == [isolated[0]['endpoint_pieces'][side]]


def test_reserved_reference_and_frozen_search():
    reference = study.read_reference()
    assert study.reference() == reference
    assert reference['capped_at_third_height']['connected']
    raw = _read(
        'inclined_selector_observations_v1.json.gz',
        '4e5a0c934467606fbdceae8d0891e0b84c18fc88e9a06cb520dafbb7349480e0',
    )
    saved = json.loads(gzip.decompress(raw))
    for name in ('reclosing', 'overlapping', 'reserved', 'vertical'):
        assert Counter(p['status'] for p in saved[name]['proposals']) == {
            'open_at_base': 4,
            'verified': 1,
        }
    assert Counter(p['status'] for p in saved['yawed']['proposals']) == {
        'open_at_base': 8
    }
