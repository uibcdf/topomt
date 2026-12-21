"""Select the orientation on the reserved non-axial wall."""

import gzip
import json
from collections import Counter

import pytest

from devtools.benchlab import oblique_separator as study
from devtools.benchlab.surface_pass import _read
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_oblique_separator_and_controls(backend):
    ref = study.read_reference()
    row = study.observe(ref, backend=backend)
    assert row['oblique']['status'] == 'resolved'
    assert row['oblique']['selected'][0]['normal'] == [4, 1]
    assert row['oblique']['selected'][0]['offset_nm'] == '3/8'
    assert row['axial']['selected'][0]['normal'] == [1, 0]
    assert row['axial']['selected'][0]['offset_nm'] == '3/32'
    assert row['detached']['status'] == 'unresolved'
    assert row['detached']['finite_route']['status'] == 'connected'
    assert ref['capped_at_closure']['connected']


def test_oblique_reference_and_recorded_observations():
    assert study.reference() == study.read_reference()
    raw = _read(
        'oblique_separator_observations_v1.json.gz',
        '7c0cff7f1f73b46a2ad442cb41ad28318027c87e71a3299a8f95ea9dc8434791',
    )
    frozen = json.loads(gzip.decompress(raw))
    assert Counter(row['status'] for row in frozen['oblique']['proposals']) == {
        'verified': 1,
        'unresolved': 2,
        'no_reclosure': 27,
    }
    assert [row['connected'] for row in frozen['registered']] == [
        False,
        True,
        False,
        True,
        True,
    ]
