"""Check the two-anchored, analytically bounded one-opening control."""

import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab.well_collar import (
    ANCHORS,
    CASE,
    PROTOCOL,
    anchor_reference,
    fixture,
)


def test_only_four_cardinal_atoms_change_and_the_two_limits_separate():
    uniform, collar = (fixture(case) for case in ('uniform', 'collar'))
    assert len(uniform.atoms) == len(collar.atoms) == 97
    assert uniform.domain == collar.domain
    edits = [(a, b) for a, b in zip(uniform.atoms, collar.atoms, strict=True) if a != b]
    assert len(edits) == 4
    assert all(
        a.source_id == b.source_id
        and a.center == b.center
        and a.center[2] == F(1, 2)
        and a.radius == F(1, 8)
        and b.radius == F(9, 64)
        for a, b in edits
    )
    for case, model, state_at_intermediate in (
        ('uniform', uniform, 'open'),
        ('collar', collar, 'enclosed'),
    ):
        intermediate = replace(model, probe=F(15, 128))
        assert (
            anchor_reference(intermediate, case, ANCHORS['lower'])['access']
            == state_at_intermediate
        )
        contact = replace(model, probe=F(1, 8))
        assert anchor_reference(contact, case, ANCHORS['lower'])['fit'] == 'contact'
        assert (
            anchor_reference(contact, case, ANCHORS['interlayer'])['access']
            == 'enclosed'
        )


@pytest.mark.parametrize(
    ('case', 'digest', 'middle_type'),
    [
        (
            'uniform',
            'fa548d735c931c8c98529d43d1950e27dfcb0e57f5d8265bc0ceeece22f3310c',
            'pocket',
        ),
        (
            'collar',
            'aa77735db157736cc389a046cd2b57610081da12d5c06243d0cd27d6b1fb60d7',
            'void',
        ),
    ],
)
def test_checked_well_readback_reconciles_volume_and_fit_with_ownership(
    case, digest, middle_type
):
    payload = (CASE / f'{case}_v1.json.gz').read_bytes()
    assert sha256(payload).hexdigest() == digest
    result = json.loads(gzip.decompress(payload))
    assert result['protocol_sha256'] == PROTOCOL
    assert result['source_sha256'] == fixture(case).source_sha256
    assert result['backends'] == ['python', 'rust']
    first, middle, interlayer, exhausted = result['captures']
    (first_parent,) = first['parents']
    assert first_parent['type'] == 'pocket' and len(first_parent['openings']) == 1
    (middle_parent,) = middle['parents']
    assert middle_parent['type'] == middle_type
    area = tuple(map(F, middle_parent['opening_area_nm2']))
    assert (area == (0, 0)) == (middle_type == 'void')
    lo, hi = map(F, middle_parent['volume_nm3'])
    ref_lo, ref_hi = map(F, result['reference']['15/128']['volume_nm3'])
    assert 0 < lo <= hi and max(lo, ref_lo) <= min(hi, ref_hi)
    assert [p['type'] for p in interlayer['parents']] == ['void', 'void']
    assert exhausted['parents'] == []
    lower_contact = result['anchors']['lower']['samples'][3]
    interlayer_contact = result['anchors']['interlayer']['samples'][3]
    assert lower_contact['probe_nm'] == interlayer_contact['probe_nm'] == '1/8'
    assert lower_contact['fit'] == 'contact' and lower_contact['opening_ids'] is None
    assert (
        interlayer_contact['access'] == 'enclosed'
        and interlayer_contact['opening_ids'] == []
    )
