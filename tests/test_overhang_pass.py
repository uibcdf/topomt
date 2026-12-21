"""Track a nonmonotone wall passage and the surviving interior bypass."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import overhang_pass as study
from devtools.benchlab.surface_pass import CASE
from topomt.dfnd import available_dfnd_backends


def test_distinct_contacts_preserve_the_short_northern_band():
    model, cfg = study.fixture()
    result = study.sweep(model, cfg)
    assert [row['gap_count'] for row in result['bands']] == [0, 1, 2, 1, 0, 1, 2]
    lo, hi = map(F, result['bands'][3]['height_band_nm'])
    assert 0 < hi - lo < F(1, 100000)
    assert result['events'][2]['contributors'][0]['atoms'] == [7, 17]
    assert result['events'][3]['contributors'][0]['atoms'] == [6, 17]


def test_frozen_overhang_reference_and_all_band_routes():
    ref = study.read_reference()
    assert study.reference() == ref
    raw = (CASE / 'overhang_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '42bea6d44cbd687cfe035c96965ac966deaa6ca15b482710641072a2762c8a34'
    )
    saved = json.loads(gzip.decompress(raw))
    assert [len(routes) for routes in saved['traced_routes']] == [0, 1, 2, 1, 0, 1, 2]
    assert [r['connected'] for r in saved['registered']] == [
        r['connected'] for r in ref['slabs']
    ]
    assert ref['capped_at_closure']['inventory'] == [1, 2]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_slices_close_while_the_capped_interior_remains_connected(backend):
    ref = study.read_reference()
    row = study.observe(ref, backend=backend)
    assert [c['connected'] for c in row['registered']] == [
        False,
        True,
        False,
        True,
        True,
    ]
    assert row['full_passage']['status'] == 'connected'
    assert ref['capped_at_closure']['connected']
