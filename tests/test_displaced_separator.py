"""Choose a divider using native wall and route evidence before scoring it."""

import gzip
import json
from hashlib import sha256

import pytest

from devtools.benchlab import displaced_separator as study
from devtools.benchlab.surface_pass import CASE
from topomt.dfnd import available_dfnd_backends


def test_frozen_reference_and_observations_keep_the_selectors_blind_transfer():
    ref = study.read_reference()
    assert study.reference() == ref
    raw = (CASE / 'displaced_separator_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '659e9740330331b2e7fb89b8ece462258ff2e90d9209d1852b0916b71cc9783d'
    )
    saved = json.loads(gzip.decompress(raw))
    assert [row['connected'] for row in saved['registered']] == [
        row['connected'] for row in ref['slabs']
    ]
    trials = saved['displaced']['proposals']
    assert len(trials) == 5
    assert [trial['plane_nm'] for trial in trials if trial['status'] == 'verified'] == [
        '3/32'
    ]
    assert ref['capped_at_closure']['connected']


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_displaced_separator_recovers_the_reserved_middle_plane(backend):
    ref = study.read_reference()
    result = study.observe(ref, backend=backend)
    assert result['displaced']['status'] == 'resolved'
    assert result['displaced']['selected'][0]['plane_nm'] == '3/32'
    assert result['displaced']['midpoint_nm'] == '3/64'
    assert result['centered']['selected'][0]['plane_nm'] == '0'
    assert result['detached']['status'] == 'unresolved'
    assert result['detached']['finite_route']['status'] == 'connected'
    assert ref['capped_at_closure']['connected']
