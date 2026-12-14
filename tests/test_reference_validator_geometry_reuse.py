"""A single checked cell inventory feeds the signed face calculation."""

from fractions import Fraction as F
from math import isqrt

import pytest

from devtools.reference_validator.edge_volume import (
    edge_volume_certificate,
    edge_volume_proposal,
)
from devtools.reference_validator.model import (
    Box,
    Model,
    encode_point,
    encode_scalar,
    point,
    record_digest,
)
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import (
    edge_progress,
    edge_volume,
    power_cells,
    verify,
)
from devtools.reference_validator.volume_request import VolumeRequest


def _case():
    model = Model.from_spheres(
        [(0, 0, 0)],
        [F(isqrt(3 << 160), 1 << 80)],
        0,
        domain=Box(point((-1, -1, -1)), point((1, 1, 1))),
    )
    return model, topology_certificate(model), VolumeRequest(F(8, 2**32), F(1, 2**32))


def test_no_rebuild_on_higher_precision_and_no_trust_across_calls(monkeypatch):
    model, proof, request = _case()
    calls = []
    original = power_cells._planes

    def record(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(power_cells, '_planes', record)
    monkeypatch.setattr(edge_volume, '_planes', record, raising=False)
    cert = edge_volume_certificate(model, proof, request)
    assert cert['bits'] > 64 and len(calls) == 1
    assert verify(model, cert)['precision_status'] == 'resolved'
    assert len(calls) == 2
    cert['topology_certificate']['cells'][0]['edges'].pop()
    with pytest.raises(ValueError, match='edge'):
        verify(model, cert)
    assert len(calls) == 3


def test_piece_hash_matches_canonical_document_including_empty_support():
    model, proof, request = _case()
    plan = edge_progress.prepare_work(
        model, edge_volume_proposal(model, proof, request)
    )
    assert plan.pieces
    for pieces in ((), plan.pieces):
        golden = record_digest(
            {
                'length_unit': 'nm',
                'pieces': [
                    {
                        'center': encode_point(c),
                        'radius': encode_scalar(r),
                        'triangle': [encode_point(p) for p in tri],
                        'region_id': region,
                    }
                    for c, r, tri, region in pieces
                ],
            }
        )
        assert edge_progress._frontier_digest(pieces) == golden
        if pieces:
            assert plan.frontier_sha256 == golden
            assert edge_progress._frontier_digest(pieces[::-1]) != golden


def test_prepared_affine_forms_keep_each_canonical_rational_plane():
    from devtools.reference_validator.power_contracts import proposed_planes

    model = Model.from_spheres(
        [
            (0, 0, 0),
            (F(2, 11), F(-5, 9), F(7, 3)),
            (0, 0, 0),
            (F(1, 2**80), F(1, 3), F(3, 5)),
        ],
        [F(2, 13), F(3, 4), F(4, 5), F(2, 19)],
        F(7, 15),
        domain=Box(point((-2, -2, -3)), point((2, 2, 3))),
    )
    forms = power_cells._power_forms(model)
    for owner in (*model.atoms, None):
        assert power_cells._planes(model, owner, forms=forms) == proposed_planes(
            model, owner
        )
