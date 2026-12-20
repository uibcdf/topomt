"""Test the matched intervention in the west arm of the displaced junction."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import narrow_junction_arm as study
from topomt.dfnd import available_dfnd_backends


def test_neck_intervention_preserves_atom_centers_and_the_reference_voxel():
    base, changed, design, _, _ = study.fixture()
    support = study.check_intervention(base, changed, design)
    assert len(support['changed_atom_ids']) == 4
    assert support['plane_nm'] == '-1/2'
    assert support['distance_to_junction_nm'] == '3/4'
    assert support['expanded_radius_nm'] == str(F(63, 256))
    assert changed.probe == base.probe
    assert changed.domain == base.domain


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_narrow_arm_retains_the_frozen_junction_after_a_resolved_area_loss(backend):
    raw = (study.CASE / 'observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        'ed1220f8b9cf5d11f227924e846a90b6997d6c979ce55bf1ef122e82674d724c'
    )
    record = json.loads(gzip.decompress(raw))
    assert (record['input_sha256'], record['protocol_sha256']) == (
        study.INPUT,
        study.PROTOCOL,
    )
    base, changed, _, _, _ = study.fixture()
    base_native = study.junction.native(base, backend)[-1]
    narrow_native = study.junction.native(changed, backend)[-1]
    assert narrow_native == record['prediction']['baseline']
    assert narrow_native['public'] == {'channel': 1, 'mouth': 3}
    assert narrow_native['inference'] == base_native['inference']
    areas = record['reference']['sections']
    at_neck = areas['-1/2']
    assert F(0) < F(at_neck['narrow']['area_nm2'][0])
    assert 50 * F(at_neck['narrow']['area_nm2'][1]) < F(at_neck['base']['area_nm2'][0])
    assert areas['0']['narrow'] == areas['0']['base']
    for order in record['observation']['displacement'].values():
        for section in order.values():
            assert section['status'] == 'connected'
            assert set(section['gates']) == {'north', 'west', 'upper'}
            assert all(F(g['shift_nm']) == 0 for g in section['gates'].values())
            assert section['gates']['west']['distance_to_neck_nm'] == '11/20'
