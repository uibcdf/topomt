"""Whole-hull volume is independent of size filters and mouth registration."""

from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.probe_access_volumes import native_result
from devtools.reference_validator.edge_volume import edge_volume_proposal
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify._interval import _Interval
from devtools.reference_validator.volume_request import VolumeRequest
from tests.test_dfnd_contact_controls import _check_hull
from tests.test_feature_center_volume import _bounds
from tests.test_feature_face_contacts import _result
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _volume(record):
    if record['status'] != 'exact':
        return _Interval(*_bounds(record))
    for q in [record['volume'], *record['interval']]:
        assert puw.get_value(q, to_unit='nm**3') == 0
    return _Interval(F(0), F(0))


def _balanced(residual):
    assert residual.lower <= 0 <= residual.upper
    assert residual.upper - residual.lower <= F(1, 10**12)


def _check(view):
    ocean, enclosed = _volume(view['ocean']), _volume(view['enclosed'])
    _balanced(_volume(view['fit']) - ocean - enclosed)
    for kind in ['ocean', 'enclosed']:
        parts = [r for r in view['components'].values() if r['access'] == kind]
        assert (view[kind]['status'] == 'exact') == (not parts)
        total = _Interval(F(0), F(0))
        for row in parts:
            assert bool(row['opening_ids']) == (kind == 'ocean')
            total += _volume(row)
        _balanced(_volume(view[kind]) - total)


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('probe,exits', [(1.2, 4), (1.4, 0), (1.7, None)])
def test_tetrahedron_access_does_not_require_a_mouth_feature(probe, exits, backend):
    topo = _result(probe, name='regular_tetrahedron', backend=backend)
    before = topo.to_records()
    view = topo.get_center_volume_balance()
    assert topo.to_records() == before
    assert view['result_key'] == topo.dfnd.dfn.parameters['result_key']
    assert view['mesh_key'] == topo.dfnd.get_face_contacts()['mesh_key']
    assert view['structure_index'] == 0 and view['min_size'] == 0
    assert puw.get_value(view['probe_radius'], to_unit='angstroms') == pytest.approx(
        probe
    )
    _check(view)
    if exits is None:
        assert not view['components'] and not topo
        assert view['fit']['status'] == 'exact'
        return
    (row,) = view['components'].values()
    assert len(row['opening_ids']) == exits
    assert row['reporting'] == 'registered'
    assert row['feature_id'] == next(iter(topo))
    assert row['component_key'] == topo[row['feature_id']].component_key
    feature = topo.get_feature_center_volume(row['feature_id'])
    assert _bounds(view['fit']) == _bounds(row) == _bounds(feature)


def test_split_gates_use_one_integral_per_tetrahedron(monkeypatch):
    from topomt.dfnd import volume_balance

    visible = _result(1.4, min_size=3)
    hidden = _result(1.4, min_size=4)
    visible.rename_feature('POC-1', 'other')
    before = visible.get_center_volume_balance()
    assert {c['feature_id'] for c in before['components'].values()} == {
        'other',
        'POC-2',
    }
    calls = []
    original = volume_balance._cell_integrals

    def count(atlas, ids, graph, members):
        calls.append(ids)
        return original(atlas, ids, graph, members)

    monkeypatch.setattr(volume_balance, '_cell_integrals', count)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        after = hidden.get_center_volume_balance()
        _check(after)
    assert len(calls) == len(set(calls)) == 4
    assert before['result_key'] == after['result_key']
    assert before['fit'] == after['fit'] == after['ocean']
    assert not hidden and after['min_size'] == 4
    assert sum(len(row['region_ids']) for row in after['components'].values()) == 6
    for cid, row in after['components'].items():
        assert row == dict(
            before['components'][cid], feature_id=None, reporting='below_min_size'
        )
    after['components'][1]['opening_ids'].clear()
    assert hidden.dfnd.dfn.region_graph['components'][0]['opening_ids']


def test_open_and_sealed_components_at_the_same_probe():
    from devtools.benchlab.shell_access_volumes import _reference_volume

    xyz = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1), (-3, -3, -3)]
    model = _check_hull(xyz, [F(19, 16)] * 5, F(1, 2), (2, 1))
    reference = verify(
        model,
        edge_volume_proposal(
            model, topology_certificate(model), VolumeRequest(relative=F(1, 2**40))
        ),
    )
    expected = _reference_volume(model, reference)
    topo = _topography_from_dfnd_result(None, *native_result(model, backend='python'))
    view = topo.get_center_volume_balance()
    _check(view)
    assert len(view['components']) == 2
    for name in ['ocean', 'enclosed']:
        assert _volume(view[name]).lower > 0
    _balanced(expected - _volume(view['ocean']) - _volume(view['enclosed']))
    for row in view['components'].values():
        assert row['access'] == (
            'enclosed' if topo[row['feature_id']].feature_type == 'void' else 'ocean'
        )
        assert _bounds(row) == _bounds(
            topo.get_feature_center_volume(row['feature_id'])
        )


def test_removed_support_cannot_create_a_zero_or_a_sealed_volume():
    with pytest.raises(ValueError, match='shared_faces'):
        tpm.Topography().get_center_volume_balance()
    with pytest.raises(ValueError, match='shared_faces'):
        _result(
            1.4, connectivity_policy='local_capacity', dry_adjacency='face'
        ).get_center_volume_balance()
    for field in ('openings', 'nodes', 'cells', 'components', 'patches'):
        topo = _result(1.2, name='regular_tetrahedron')
        topo.dfnd.dfn.region_graph[field].clear()
        with pytest.raises(ValueError):
            topo.get_center_volume_balance()
    topo = _result(1.4)
    topo.dfnd.dfn.region_graph['components'][0]['opening_ids'].clear()
    with pytest.raises(ValueError):
        topo.get_center_volume_balance()


def test_recording_survives_provider_absence_and_reuse(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.7, name='regular_tetrahedron')
    with ackredit.session('center-volume-balance'):
        for _ in range(2):
            view = topo.get_center_volume_balance()
            assert {
                r['context']['method'] for r in tpm.get_attribution(view)['references']
            } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    unavailable = topo.get_center_volume_balance()
    assert view['fit'] == unavailable['fit']
    assert unavailable['scientific_attribution']['status'] == 'unavailable'
    assert unavailable['source_attribution'] == topo.dfnd.attribution


def test_detaching_a_parent_preserves_access_without_claiming_a_filter():
    topo = _result(1.2, name='regular_tetrahedron')
    before = topo.get_center_volume_balance()
    (key,) = topo
    topo.remove_feature(key)
    assert not topo
    after = topo.get_center_volume_balance()
    assert after['ocean'] == before['ocean']
    assert after['components'][1] == dict(
        before['components'][1], reporting='unregistered', feature_id=None
    )


def test_unresolved_class_has_no_estimate():
    from topomt.dfnd.volume_balance import _class_volume

    for pair in [(F(0), F(1, 2**192)), (F(1), F(2))]:
        record = _class_volume([pair])
        assert record['status'] == 'unresolved'
        assert record['volume'] is None and record['interval'] is not None
