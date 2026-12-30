"""Check the opt-in ordinary mesh handoff through the public DFND entry point."""

import sys
from pathlib import Path

import numpy as np
import pytest
from depdigest import is_installed

import topomt as tpm
from devtools.benchlab.trux_clipper_replay import _public_registry_receipt
from devtools.benchlab.trux_receiving import normalized
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt.dfnd import DelaunayFlowNetwork, DFNDMeshConfig, DFNDQuery

GATES = Path(tpm.__file__).parent / 'data/systems/synthetic/separated_gates.pdb'


def test_default_config_keeps_existing_scipy_identity():
    assert DFNDMeshConfig().triangulation_provider == 'scipy'
    assert 'triangulation_provider' not in DFNDMeshConfig().to_dict()
    with pytest.raises(ValueError, match='triangulation_provider'):
        DFNDMeshConfig(triangulation_provider='unknown')
    with pytest.raises(ValueError, match='trux_tie_policy'):
        DFNDMeshConfig(trux_tie_policy='symbolic')


def test_optional_trux_installation_and_explicit_scipy_retry(monkeypatch):
    options = dict(method='dfnd', connectivity_policy='shared_faces', backend='python')
    try:
        with monkeypatch.context() as patch:
            patch.setitem(sys.modules, 'trux', None)
            is_installed.cache_clear()
            with pytest.raises(ImportError, match='installed T-Rux'):
                tpm.get_topography(
                    str(GATES),
                    mesh_config=DFNDMeshConfig(triangulation_provider='trux'),
                    **options,
                )
    finally:
        is_installed.cache_clear()
    topo = tpm.get_topography(str(GATES), **options)
    assert topo.dfnd.mesh_config.triangulation_provider == 'scipy'
    assert 'triangulation_provider_info' not in topo.dfnd.raw['parameters']


def test_trux_opt_in_from_public_entry_preserves_gate_passage_and_attribution():
    from fractions import Fraction as F

    trux = pytest.importorskip('trux')
    config = DFNDMeshConfig(triangulation_provider='trux', trux_tie_policy='symbolic')
    results = [
        tpm.get_topography(
            str(GATES),
            method='dfnd',
            mesh_config=mesh,
            query=DFNDQuery(probe_radius=0.14, connectivity_policy='shared_faces'),
            backend='python',
            workers=1,
        )
        for mesh in (DFNDMeshConfig(), config)
    ]
    reference, alternative = [t.dfnd for t in results]
    a, b = [
        normalized(r.network.mesh.oriented_simplices, r.network.simplex_neighbors)
        for r in (reference, alternative)
    ]
    for first, second in zip(a, b, strict=True):
        np.testing.assert_array_equal(first, second)
    origin = alternative.raw['parameters']['triangulation_provider_info']
    assert origin['native_sha256'] == trux.provider_info().native_sha256
    assert reference.network.substrate_key != alternative.network.substrate_key
    assert (
        alternative.at_probe(tpm.pyunitwizard.quantity(0.1, 'nm')).network
        is alternative.network
    )
    anchors = [
        tpm.pyunitwizard.quantity([x, 0, F(3, 20)], 'nm') for x in (F(-2, 5), F(2, 5))
    ]
    assert [t.get_point_passage(*anchors)['status'] for t in results] == [
        'separate'
    ] * 2
    assert 'qhull' not in {
        r['context']['method'] for r in alternative.network.attribution['references']
    }
    assert 'trux' in {
        r['context']['method'] for r in alternative.network.attribution['references']
    }
    baseline, opt_in = [_public_registry_receipt(topo) for topo in results]
    assert baseline['source_membership_sha256'] == opt_in['source_membership_sha256']
    assert baseline['context_sha256'] != opt_in['context_sha256']
    assert _public_registry_receipt(_restore(results[1])) == opt_in
    renamed = results[1].copy()
    original = next(
        f.feature_id for f in renamed.values() if f.feature_type == 'pocket'
    )
    renamed.rename_feature(original, 'POC-1000')
    changed = _public_registry_receipt(renamed)
    assert changed['source_membership_sha256'] == opt_in['source_membership_sha256']
    assert changed['feature_id_by_support'] != opt_in['feature_id_by_support']
    with pytest.raises(ValueError, match='mesh configuration'):
        reference.at_probe(
            tpm.pyunitwizard.quantity(0.1, 'nm'), triangulation_provider='trux'
        )


def test_checked_handoff_rejects_corrupt_slots_and_missing_sites(monkeypatch):
    trux = pytest.importorskip('trux')
    points = np.array(
        (
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, 0.0, 1.0),
            (0.0, 0.0, -2),
        )
    )
    xyz = tpm.pyunitwizard.quantity(points, 'nm')
    radii = tpm.pyunitwizard.quantity([0.2] * len(points), 'nm')
    original = trux.triangulate

    def corrupt_slots(*args, **kwargs):
        mesh = original(*args, **kwargs)
        slots = mesh.neighbor_slots.copy()
        slots[slots >= 0] = -1
        return mesh._replace(neighbor_slots=slots)

    monkeypatch.setattr(trux, 'triangulate', corrupt_slots)
    with pytest.raises(ValueError, match='Nonreciprocal'):
        DelaunayFlowNetwork.from_coordinates_and_radii(
            xyz, radii, triangulation_provider='trux'
        )

    def missing_sites(points, **kwargs):
        return original(points[:4], **kwargs)

    monkeypatch.setattr(trux, 'triangulate', missing_sites)
    with pytest.raises(ValueError, match='omitted'):
        DelaunayFlowNetwork.from_coordinates_and_radii(
            xyz, radii, triangulation_provider='trux'
        )

    def swapped_pairs(*args, **kwargs):
        mesh = original(*args, **kwargs)
        ids = mesh.edges.ids.copy()
        ids[0, :2] = ids[0, 1::-1]
        return mesh._replace(edges=mesh.edges._replace(ids=ids))

    monkeypatch.setattr(trux, 'triangulate', swapped_pairs)
    with pytest.raises(ValueError, match='unique table'):
        DelaunayFlowNetwork.from_coordinates_and_radii(
            xyz, radii, triangulation_provider='trux'
        )
