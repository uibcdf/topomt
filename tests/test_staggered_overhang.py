"""Distinguish local apertures from through passage in the same slice."""

import gzip
import json

import pytest

from devtools.benchlab import staggered_overhang as study
from devtools.benchlab.surface_pass import _read
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_local_passages_are_recovered_separately(backend):
    ref = study.read_reference()
    result = study.observe(ref, backend=backend)
    assert [row['witness_regions'] for row in result['sections']] == [
        3,
        2,
        3,
        2,
        3,
        2,
        1,
    ]
    searches = result['searches']
    assert searches['west_center']['status'] == 'resolved'
    (west,) = searches['west_center']['selected']
    assert west['offset_nm'] == '-1/4'
    assert west['schedule']['boundary_events'] == [
        dict(
            side='upper',
            height_nm='5/16',
            contributors=[
                dict(kind='edge_contact', atoms=[5]),
                dict(kind='edge_contact', atoms=[7]),
            ],
        )
    ]
    assert searches['center_east']['selected'][0]['offset_nm'] == '1/4'
    assert searches['west_east']['status'] == 'unresolved'
    diagnostic = result['diagnostic']['searches']
    assert diagnostic['west_center']['selected'][0]['offset_nm'] == '-1/4'
    assert diagnostic['center_east']['selected'][0]['offset_nm'] == '1/4'
    assert diagnostic['west_east']['status'] == 'unresolved'
    for window in (searches, diagnostic):
        assert {
            row['reason']
            for row in window['west_east']['proposals']
            if row['status'] == 'unresolved'
        } == {'The separator gaps do not match the native sectional pieces'}
    assert result['traced_cap_route']['metrics']['clear']
    assert all(ref['capped_at_closure']['connected'].values())


def test_staggered_reference_and_frozen_observations():
    ref = study.read_reference()
    assert study.reference() == ref
    bands = [band for wall in ref['coverage'] for band in wall['covered_bands_nm']]
    assert bands[0][0] == '0'
    assert all(a[1] == b[0] for a, b in zip(bands, bands[1:]))
    assert bands[-1][1] == ref['capped_at_closure']['height_nm']
    raw = _read(
        'staggered_overhang_observations_v1.json.gz',
        '3821a48797eccedf5676d03f51d67c748cb638ede18f31f2cfa1f16a002da4f1',
    )
    saved = json.loads(gzip.decompress(raw))
    assert saved['traced_cap_route']['metrics']['points_nm'] == ref['capped_route_nm']
    assert saved['searches']['west_center']['status'] == 'unresolved'
    new_raw = _read(
        'staggered_overhang_observations_v2.json.gz',
        'a5fe6dcfd9d126c3880f2e7ac682ae2f9382408b0046029136d653891e22b760',
    )
    current = json.loads(gzip.decompress(new_raw))
    assert current['searches']['west_center']['status'] == 'resolved'
    for key in ('sections', 'diagnostic', 'traced_cap_route'):
        assert current[key] == saved[key]
