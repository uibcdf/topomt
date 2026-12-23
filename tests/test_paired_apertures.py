"""Check that the reserved matched edit leaves the near chamber intact."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab.elbow_evaluation import changed_balls_clear_box
from devtools.benchlab.paired_apertures import (
    NEAR,
    PROTOCOL,
    PROTOCOL_PATH,
    REMOTE,
    chamber_box,
    geometry,
)
from devtools.benchlab.ranked_window import select_by_area


def test_matched_edit_changes_only_the_remote_ring_and_preserves_the_near_box():
    models, paths = geometry()
    repeated, widened = models['repeated'], models['widened_remote']
    assert paths['turned'][1:] == [(F(9, 4), F(0), F(0)), (F(9, 4), F(1, 2), F(0))]
    edit = [
        (a, b) for a, b in zip(repeated.atoms, widened.atoms, strict=True) if a != b
    ]
    assert len(edit) == 4
    assert all(
        a.center == b.center
        and a.center[0] == REMOTE
        and a.radius == F(1, 8)
        and b.radius == F(15, 128)
        for a, b in edit
    )
    assert chamber_box().upper[0] == NEAR
    assert changed_balls_clear_box(repeated, widened, chamber_box())['certified']


def test_frozen_match_repeats_the_two_windows_and_exposes_the_smaller_competitor():
    payload = (
        PROTOCOL_PATH.parent / 'paired_apertures_predictions_v1.json.gz'
    ).read_bytes()
    assert sha256(payload).hexdigest() == (
        'df09ddb078003c124ebfbc7a5b4e24ea76ac79c7aff79ca246f4e3d737a086f2'
    )
    data = json.loads(gzip.decompress(payload))
    assert data['protocol_sha256'] == PROTOCOL
    models, _ = geometry()
    for name, model in models.items():
        case = data['cases'][name]
        assert case['source_sha256'] == model.digest
        assert case['area_rank'] == select_by_area(case['stations'])
        assert case['area_rank']['status'] == 'ambiguous'
        rows = {F(row['position_nm']): row for row in case['stations']}
        early, late = rows[NEAR], rows[REMOTE]
        assert early['status'] == late['status'] == 'supported'
        throat = rows[F(1)]
        assert throat['status'] == 'unresolved'
        assert F(throat['area_nm2'][1]) < F(early['area_nm2'][0])
        if name == 'repeated':
            assert early['volume_certificates'] == late['volume_certificates']
            assert early['area_nm2'] == late['area_nm2']
            assert rows[F(2)]['status'] == 'excluded'
        else:
            assert F(early['area_nm2'][1]) < F(late['area_nm2'][0])
            assert rows[F(2)]['status'] == 'supported'


@pytest.mark.parametrize(
    ('name', 'receipt_sha256', 'meets_criterion', 'minimum_disputed'),
    [
        (
            'repeated',
            '1064e66a5792f64d2a2b5b576d6f7de0e23c88a1802f31c06a5ca80720c1fe03',
            True,
            F(11, 1000),
        ),
        (
            'widened_remote',
            '6bf1239d00013b550fb1a53440c54f42fb1769bd8c344b782ea05562b353b9c5',
            False,
            F(12, 1000),
        ),
    ],
)
def test_checked_public_extents_match_continuous_volumes(
    name, receipt_sha256, meets_criterion, minimum_disputed
):
    archive = PROTOCOL_PATH.parent / f'paired_apertures_{name}_v1.json.gz'
    payload = archive.read_bytes()
    assert sha256(payload).hexdigest() == receipt_sha256
    data = json.loads(gzip.decompress(payload))
    assert data['case'] == name
    assert data['meets_case_criterion'] is meets_criterion
    assert data['backends'] == ['python', 'rust']
    prediction = (
        PROTOCOL_PATH.parent / 'paired_apertures_predictions_v1.json.gz'
    ).read_bytes()
    assert data['prediction_sha256'] == sha256(prediction).hexdigest()
    assert data['same_near_box']['certified']
    assert {F(row['east_plane_nm']) for row in data['candidates']} == {NEAR, REMOTE}
    for row in data['candidates']:
        assert row['checked_topology']['surviving_components'] == 5
        assert sorted(part[0] for part in row['part_openings'] if part) == [1, 2, 3, 4]
    public = data['public_chamber']
    assert public['extent_status'] == 'multiple_extents'
    bounds = public['volume_intervals_nm3']
    assert F(bounds['disputed'][0]) > minimum_disputed
    for field, name in (
        ('common', 'common'),
        ('possible', 'possible'),
        ('disputed', 'variable'),
    ):
        native_lo, native_hi = map(F, bounds[field])
        ref_lo, ref_hi = map(F, data['envelope'][f'{name}_volume_nm3'])
        assert max(native_lo, ref_lo) <= min(native_hi, ref_hi)
