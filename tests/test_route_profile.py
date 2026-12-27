"""A route belongs to one traversal and can be annotated more than once."""

import pickle
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.chamber_atom_roles import _tube_model
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError


@pytest.fixture(scope='module')
def tube():
    model, _ = _tube_model('original')
    topo = _capture(model)
    (channel,) = topo.get_features(by='type', value='channel')
    return topo, channel.feature_id


def _path(*x):
    return puw.quantity([[F(a, 10), 0, 0] for a in x], 'nm')


def _nm(bounds):
    return tuple(puw.get_value(q, to_unit='nm') for q in bounds)


def test_mixed_radii_position_bounds_and_detached_composition(tube):
    topo, fid = tube
    result = topo.get_feature_route_profile(fid, _path(-5, 0, 5), objective='axis')
    assert result.status == 'measured' and result.reason is None
    assert result.source_id == topo.input_context.source_id
    assert result.objective == 'axis' and result.feature_id == fid
    assert result.clearance['route_nm'] == [
        ['-1/2', '0', '0'],
        ['0', '0', '0'],
        ['1/2', '0', '0'],
    ]
    assert _nm(result.length_interval) == (1, 1)
    a, middle, b = result.spans
    assert a['atom_indices'] == tuple(range(4))
    assert b['atom_indices'] == tuple(range(8, 12))
    assert middle['atom_indices'] == tuple(range(4, 8))
    lo, hi = _nm(middle['length_interval'])
    assert (F(lo) - F(1, 2)) ** 2 <= 4 * F(39, 7168) <= (F(hi) - F(1, 2)) ** 2
    _, first, neck, second, _ = result.stations
    assert first['atom_indices'] == tuple(range(8))
    assert _nm(first['position_intervals'][0])[1] < -0.25
    assert _nm(second['position_intervals'][0])[0] > 0.25
    assert neck['limiting'] and _nm(neck['arc_interval']) == (0.5, 0.5)
    assert _nm(neck['clearance_interval']) == _nm(result.clearance['capacity_interval'])
    assert not first['limiting']
    row = result.composition(
        {i: 'middle' for i in range(4, 8)},
        label_source='selected ring',
        source_id=result.source_id,
    )
    assert row['weighting'] == 'equal_share_of_limiting_length'
    assert row['coverage']['interval'] == (lo, hi)
    assert row['labels']['middle']['fraction_of_known']['value'] == 1
    assert row['labels']['middle']['possible_fraction'] == (lo, 1)
    assert row['stations'][1]['missing'] == tuple(range(4))
    assert row['spans'][1]['by_label'] == {'middle': tuple(range(4, 8))}
    assert row['stations'][1]['coverage'] == F(1, 2)
    assert row['route_attribution'] == tpm.get_attribution(result)
    row['clearance']['route_nm'].clear()
    row['spans'][1]['by_label'].clear()
    assert len(result.clearance['route_nm']) == 3
    empty = result.composition({}, label_source='absent')
    assert empty['coverage']['value'] == 0
    assert empty['labels'] == {}
    assert _nm(empty['unknown_length_interval']) == (1, 1)
    assert empty['spans'][1]['missing'] == tuple(range(4, 8))
    full = result.composition(
        dict.fromkeys(range(12), 'ring'), label_source='all rings'
    )
    assert _nm(full['labels']['ring']['length_interval']) == (1, 1)


def test_route_vertices_follow_explicit_units_and_the_clearance_reader(tube):
    topo, fid = tube
    route = puw.quantity([[-5, 0, 0], [5, 0, 0]], 'angstroms')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        axis = topo.get_feature_route_profile(fid, route, objective='axis')
        baseline = topo.get_feature_route_clearance(fid, route)
        assert axis.clearance['route_nm'] == baseline['route_nm']
        assert _nm(axis.length_interval) == pytest.approx((1, 1))
        assert [span['atom_indices'] for span in axis.spans] == [
            tuple(range(i, i + 4)) for i in (0, 4, 8)
        ]
        assert _nm(axis.stations[2]['clearance_interval']) == _nm(
            baseline['capacity_interval']
        )


def test_revisiting_a_position_and_reloading_with_other_units(tube, monkeypatch):
    ackredit = pytest.importorskip('ackredit')
    topo, fid = tube
    with ackredit.session('route'), ackredit.capture('measure') as log:
        measured = topo.get_feature_route_profile(
            fid, _path(-5, 5, -5), objective='return'
        )
    assert log.attribution.to_dict()['items']
    assert _nm(measured.length_interval) == (2, 2)
    assert [_nm(p['arc_interval']) for p in measured.stations if p['limiting']] == [
        (0.5, 0.5),
        (1.5, 1.5),
    ]
    stored = pickle.dumps(measured)

    def fail(*a, **k):
        pytest.fail('Repeated route measurement')

    from topomt.dfnd import route_profile

    monkeypatch.setattr(route_profile, '_envelope', fail)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        with ackredit.session('history'), ackredit.capture('read') as saved:
            restored = pickle.loads(stored)
            assert tpm.get_attribution(restored) == tpm.get_attribution(measured)
            assert _nm(restored.length_interval) == (2, 2)
            assert len(restored.spans) == 6
        assert not saved.attribution.to_dict()['items']
        with ackredit.session('labels'), ackredit.capture('read') as reduction:
            row = restored.composition({4: 'marker'}, label_source='marker')
        assert len(reduction.attribution.to_dict()['uses']) == 1
        assert tpm.get_attribution(row)
        assert row['labels']['marker']['length_interval'] == row['by_atom'][4]
        assert row['objective'] == 'return'


def test_fail_closed_without_mistaking_a_blocked_path_for_an_empty_assignment(
    tube, monkeypatch
):
    topo, fid = tube
    route = _path(-5, 5)
    with pytest.raises(ArgumentError):
        topo.get_feature_route_profile(fid, route, objective=' ')
    with pytest.raises(ArgumentError):
        topo.get_feature_route_profile(fid, [1, 2], objective='test')
    profile = topo.get_feature_route_profile(fid, route, objective='test')
    with pytest.raises(ValueError, match='source'):
        profile.composition({}, label_source='marker', source_id='other')
    with pytest.raises(ValueError, match='index'):
        profile.composition({12345: 'A'}, label_source='marker')
    with pytest.raises(ArgumentError):
        profile.composition({True: 'A'}, label_source='marker')
    with pytest.raises(ValueError, match='hydrophobic_sites'):
        profile.hydrophobic_composition()
    blocked = topo.get_feature_route_profile(
        fid, puw.quantity([[0, 0, 0], [0, 0.375, 0.375]], 'nm'), objective='blocked'
    )
    assert blocked.status == 'unavailable' and blocked.reason == 'blocked_route'
    assert blocked.length_interval is None and not blocked.stations
    with pytest.raises(ValueError, match='measured'):
        blocked.composition({}, label_source='test')
    from topomt.dfnd import route_profile

    def inseparable(*args):
        raise route_profile._UnresolvedEvents()

    monkeypatch.setattr(route_profile, '_envelope', inseparable)
    unresolved = topo.get_feature_route_profile(fid, route, objective='test')
    assert unresolved.clearance['status'] == 'measured'
    assert (
        unresolved.status == 'unresolved' and unresolved.reason == 'inseparable_events'
    )
    assert not unresolved.spans and unresolved.length_interval is None


def test_optional_recorder_absence_keeps_geometry_and_assignment_credits(
    tube, monkeypatch
):
    from topomt import _ackredit

    topo, fid = tube
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    profile = topo.get_feature_route_profile(fid, _path(-5, 5), objective='test')
    row = profile.composition({4: 'marker'}, label_source='ring')
    for result in (profile, row):
        credit = tpm.get_attribution(result)
        assert credit and credit['status'] == 'unavailable' and credit['references']
