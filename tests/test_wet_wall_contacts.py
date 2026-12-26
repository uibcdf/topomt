"""Registration requires local probe reach and keeps the captured endpoints."""

from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from tests.test_component_shore_reach import _asymmetric
from tests.test_component_shore_reach import _query as _shared_query
from tests.test_dfnd_contact_controls import _PYRAMIDS
from tests.test_feature_local_beaches import _query
from tests.test_feature_shore_reach import _capture, _parents
from tests.test_shore_bounds import _five


def _ids(topo, fid, face_atoms=None):
    faces = topo.get_feature_face_contacts(fid)
    (pid,) = [
        i
        for i, piece in faces['pieces'].items()
        if piece['kind'] == 'shore'
        and (face_atoms is None or piece['sides'][0]['atom_indices'] == face_atoms)
    ]
    (rid,) = topo.get_feature_local_beaches(fid, piece_id=pid)['shores'][pid]['regions']
    return dict(piece_id=pid, region_id=rid)


def test_disk_stays_with_the_wet_parent_and_dry_bank():
    model, wet, dry, _, _ = _five(F(2), F(5))
    # The established small control retains deliberately reordered source IDs.
    legacy, fid = _query(model)
    topo = _capture(legacy.dfnd)
    ids = _ids(topo, fid)
    before = topo.to_records()
    assert topo.get_wet_wall_contacts(fid) == ()
    contact = topo.register_wet_wall_contact(fid, **ids)
    assert topo.to_records() == before
    assert contact.kind == 'reaches_shore' and contact.feature_id == fid
    assert contact.feature_support == topo.get_feature_spatial_support(fid)
    assert contact.support.context == contact.feature_support.context
    assert contact.support.dimension == 2
    assert contact.wet_atom_indices == (4, 7, 31, 99)
    assert contact.dry_atom_indices == (4, 7, 16, 31)
    bank = topo.dfnd.dfn.components.get_component_by_key(contact.dry_component_key)
    assert bank.side == 'dry' and bank.node_indices == [contact.dry_tetrahedron_id]
    x, q, y = contact.probe_center_nm, contact.shore_point_nm, contact.past_beach_nm
    assert point_is_free(model, x) and contains(wet, x) and not contains(dry, x)
    assert contains(wet, q) and contains(dry, q) and q[2] == 0
    assert contains(dry, y) and not contains(wet, y)
    assert _squared(x, y) < model.probe**2
    # Independent support lines of the original triangle in the z=0 plane.
    edge_distances = (
        (F(3, 16) - q[0]) ** 2,
        (q[0] + 2 * q[1] + F(5, 16)) ** 2 / 5,
        (q[0] - 2 * q[1] + F(5, 16)) ** 2 / 5,
    )
    r2 = contact.radius_squared_nm2
    assert 0 < r2 < min(edge_distances)
    # Certify sqrt(|x-q|²) + sqrt(r²) < probe without floating point.
    d2 = _squared(x, q)
    slack = model.probe**2 - d2 - r2
    assert slack > 0 and slack**2 > 4 * d2 * r2
    assert topo.register_wet_wall_contact(fid, **ids) is contact
    assert _restore(topo).get_wet_wall_contacts(fid) == (contact,)

    copied = topo.copy(deep=False)
    copied.rename_feature(fid, 'renamed')
    (renamed,) = copied.get_wet_wall_contacts('renamed')
    assert renamed.feature_id == 'renamed' and renamed.support == contact.support
    copied.remove_feature('renamed')
    assert topo.get_wet_wall_contacts(fid) == (contact,)
    topo.replace_feature(fid, type(topo[fid])(feature_id=fid))
    assert topo.get_wet_wall_contacts(fid) == ()


@pytest.mark.parametrize('probe,status', [(F(15, 4), 'threshold'), (F(31, 8), 'gap')])
def test_contact_cutoff_preserves_the_registry(probe, status):
    legacy, fid = _query(_five(F(5, 2), probe)[0])
    topo = _capture(legacy.dfnd)
    ids = _ids(topo, fid)
    before = topo.to_records()
    with pytest.raises(ValueError, match=status):
        topo.register_wet_wall_contact(fid, **ids)
    assert topo.get_wet_wall_contacts(fid) == () and topo.to_records() == before


def test_remote_reach_does_not_register_a_local_contact():
    _, data = _asymmetric()
    topo = _capture(data)
    (fid,) = _parents(topo)
    ids = _ids(topo, fid, [0, 2, 4])
    row = topo.get_feature_shore_reach(fid, piece_id=ids['piece_id'])['shores'][
        ids['piece_id']
    ]
    assert row['local_status'] == 'gap' and row['remote']['status'] == 'reached'
    with pytest.raises(ValueError, match='gap'):
        topo.register_wet_wall_contact(fid, **ids)
    assert topo.get_wet_wall_contacts(fid) == ()


def test_admission_requires_positive_area_policy_and_a_captured_parent():
    topo, fid = _query(_five(F(2), F(5))[0])
    ids = _ids(topo, fid)
    with pytest.raises(ValueError, match='positive_area'):
        topo.register_wet_wall_contact(fid, **ids)
    topo = _capture(topo.dfnd)
    ids = _ids(topo, fid)
    for changes in ({'piece_id': False}, {'region_id': 99}, {'max_cuts': 17}):
        with pytest.raises(ValueError):
            topo.register_wet_wall_contact(fid, **(ids | changes))
    manual = tpm.Topography()
    fid = manual.add_new_feature('pocket')
    with pytest.raises(ValueError, match='captured'):
        manual.register_wet_wall_contact(fid, **ids)


def test_one_shore_does_not_merge_distinct_local_parents():
    xyz = list(_PYRAMIDS)
    h = F(63, 64)
    xyz[0], xyz[2] = (-h, -h, 0), (h, h, 0)
    _, data = _shared_query(
        xyz, [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)], F(5, 8), (2, 2)
    )
    topo = _capture(data)
    first, second = _parents(topo)
    a, b = (topo.get_feature_local_beaches(fid)['shores'] for fid in (first, second))
    pid = min(a.keys() & b.keys())
    (r1,), (r2,) = tuple(a[pid]['regions']), tuple(b[pid]['regions'])
    with pytest.raises(ValueError, match='region of the selected'):
        topo.register_wet_wall_contact(first, piece_id=pid, region_id=r2)
    left = topo.register_wet_wall_contact(first, piece_id=pid, region_id=r1)
    right = topo.register_wet_wall_contact(second, piece_id=pid, region_id=r2)
    assert left.shore_polygon_nm == right.shore_polygon_nm
    assert left.dry_component_key == right.dry_component_key
    assert (
        left.feature_support != right.feature_support and left.support != right.support
    )


def test_old_snapshot_and_attribution(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    legacy, fid = _query(_five(F(2), F(5))[0])
    topo = _capture(legacy.dfnd)
    del topo._wet_wall_contacts
    topo = _restore(topo)
    assert topo.get_wet_wall_contacts(fid) == ()
    ids = _ids(topo, fid)
    with ackredit.session('local-wall-contact'):
        contact = topo.register_wet_wall_contact(fid, **ids)
    saved = _ackredit.attribution_of(contact)
    assert saved['status'] == 'recorded'
    assert {r['context']['method'] for r in saved['references']} == {
        'component_analysis'
    }

    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    restored = _restore(topo)
    (readback,) = restored.get_wet_wall_contacts(fid)
    assert restored.register_wet_wall_contact(fid, **ids) is readback
    assert _ackredit.attribution_of(readback) == saved
    new = _capture(legacy.dfnd)
    fallback = new.register_wet_wall_contact(fid, **ids)
    assert fallback == contact
    assert _ackredit.attribution_of(fallback)['status'] == 'unavailable'
