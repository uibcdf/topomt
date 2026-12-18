"""Area of the distinct wet–dry polygons incident on a finite parent."""

from fractions import Fraction as F
from math import inf, nextafter

import pytest

from tests.test_feature_face_contacts import _result
from tests.test_feature_shore_areas import _area, _interval, _target
from tests.test_feature_shore_reach import _PASSAGES, _capture, _parents
from tests.test_swept_component import _asymmetric, _ring, _split
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends

_FIELDS = ('total', 'union', 'local', 'remote', 'overlap', 'local_only', 'remote_only')


def _balance(row):
    intervals = {k: _interval(row[k]) for k in _FIELDS}
    for key, parts in (
        ('union', ('local_only', 'remote_only', 'overlap')),
        ('local', ('local_only', 'overlap')),
        ('remote', ('remote_only', 'overlap')),
        ('union', ('local', 'remote_only')),
    ):
        lo, hi = intervals[key]
        assert 0 <= lo <= hi <= intervals['total'][1]
        assert sum(intervals[k][0] for k in parts) <= hi
        assert sum(intervals[k][1] for k in parts) >= lo


def _check(topo, fid, result, *, individual=True):
    contacts = topo.get_feature_face_contacts(fid)
    assert result['result_key'] == contacts['result_key']
    assert result['mesh_key'] == contacts['mesh_key']
    assert result['component_key'] == topo[fid].component_key
    assert set(result['sources']) == set(topo[fid].region_ids)
    areas = result['shores']
    assert set(areas) == {
        i for i, p in contacts['pieces'].items() if p['kind'] == 'shore'
    }
    assert result['leaves'] == sum(row['leaves'] for row in areas.values())
    assert result['undecided'] == sorted(
        i
        for i, row in areas.items()
        if _interval(row['union'])[0] == 0 < _interval(row['union'])[1]
    )
    for pid, row in areas.items():
        _balance(row)
        assert row['piece_id'] == pid
        assert row['polygon_nm'] == contacts['pieces'][pid]['polygon_nm']
        assert row['local_region_ids'] == [
            r
            for r in contacts['cells'][row['wet_tetrahedron_id']]['region_ids']
            if r in result['sources']
        ]
        if individual:
            one = topo.get_feature_shore_areas(
                fid,
                piece_id=pid,
                depth=row['depth'],
                source_depth=result['source_depth'],
            )
            for k in _FIELDS:
                assert _interval(row[k]) == _interval(one[k])
    _balance(result)
    for key in _FIELDS:
        # Undo at most one outward step at each endpoint. Both the sum
        # and the individual records enclose the same unrounded sum.
        bounds = [_interval(row[key]) for row in areas.values()]
        lo, hi = _interval(result[key])
        assert lo <= hi
        assert sum(a for a, _ in bounds) <= nextafter(lo, inf)
        assert sum(b for _, b in bounds) >= nextafter(hi, -inf)
        assert lo <= sum(F(nextafter(a, inf)) for a, _ in bounds)
        assert hi >= sum(F(nextafter(b, -inf)) for _, b in bounds)


def test_no_shore_has_zero_area_and_reuses_credit(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    fid = _parents(topo)[0]
    with ackredit.session('shore-coverage'):
        for _ in range(2):
            row = topo.get_feature_shore_coverage(fid)
            _check(topo, fid, row)
            assert not row['shores'] and not row['undecided']
            for key in _FIELDS:
                assert row[key]['status'] == 'exact'
                assert _area(row[key]['area']) == 0
            assert row['source_attribution'] == topo.dfnd.attribution
            assert {
                r['context']['method']
                for r in row['scientific_attribution']['references']
            } == {'component_analysis'}
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    assert (
        topo.get_feature_shore_coverage(fid)['scientific_attribution']['status']
        == 'unavailable'
    )


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_remote_only_and_repeated_dry_neighbor(backend):
    _, data = _asymmetric()
    topo = _capture(data, backend)
    (fid,) = _parents(topo)
    before = topo.to_records()
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        result = topo.get_feature_shore_coverage(
            fid, depth=10, source_depth=1, max_width=puw.quantity(0.0, 'angstroms**2')
        )
    _check(topo, fid, result)
    assert len(result['shores']) == 2
    assert len({s['dry_tetrahedron_id'] for s in result['shores'].values()}) == 1
    remote = result['shores'][_target(topo, fid, [0, 2, 4])]
    assert _interval(remote['local']) == (0, 0)
    assert _interval(remote['remote_only']) == _interval(remote['union'])
    assert _interval(result['remote_only'])[0] >= _interval(remote['union'])[0] > 0
    assert result['union']['status'] == 'unresolved' and result['union']['area'] is None
    assert topo.to_records() == before
    topo.rename_feature(fid, 'test')
    wide = topo.get_feature_shore_coverage(
        'test', depth=10, source_depth=1, max_width=puw.quantity(500.0, 'angstroms**2')
    )
    assert _area(wide['max_width']) == pytest.approx(5.0)
    assert wide['union']['status'] == 'bounded' and wide['union']['area'] is not None
    assert _interval(wide['union']) == _interval(result['union'])


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_split_sources_have_independent_areas_and_widths(backend):
    _, data = _split()
    topo = _capture(data, backend)
    a, b = _parents(topo)
    left, right = [topo.get_feature_shore_coverage(fid, depth=8) for fid in (a, b)]
    assert set(left['sources']).isdisjoint(right['sources'])
    assert left['shores'].keys() == right['shores'].keys()
    for fid, row in ((a, left), (b, right)):
        _check(topo, fid, row)
        assert _interval(row['overlap'])[0] > 0
        assert row['union']['area'] is None
        for shore in row['shores'].values():
            assert len(shore['local_region_ids']) == 1
    widths = [
        hi - lo for lo, hi in (_interval(s['union']) for s in left['shores'].values())
    ]
    lo, hi = _interval(left['union'])
    width = float((max(widths) + hi - lo) / 2)
    checked = topo.get_feature_shore_coverage(
        a, depth=8, max_width=puw.quantity(width, 'nm**2')
    )
    assert all(s['union']['status'] == 'bounded' for s in checked['shores'].values())
    assert checked['union']['status'] == 'unresolved'


def test_sealed_cell_and_threshold():
    from tests.test_feature_local_beaches import _query
    from tests.test_shore_bounds import _five

    _, data = _ring()
    topo = _capture(data)
    (fid,) = _parents(topo)
    result = topo.get_feature_shore_coverage(fid, depth=8)
    _check(topo, fid, result)
    assert _interval(result['remote']) == (0, 0)
    assert _interval(result['local_only']) == _interval(result['union'])
    assert _interval(result['local'])[0] > 0
    model, *_ = _five(F(5, 2), F(15, 4))
    topo, fid = _query(model)
    result = topo.get_feature_shore_coverage(fid, depth=0)
    assert _interval(result['total'])[0] > 0
    assert _interval(result['union']) == (0, 0)
    assert result['undecided'] == []


def test_reject_bad_support_and_bad_controls():
    _, data = _asymmetric()
    topo = _capture(data)
    (fid,) = _parents(topo)
    for kw in (
        {'depth': -1},
        {'source_depth': True},
        {'depth': 19},
        {'max_width': 0.1},
        {'max_width': puw.quantity(5.0, 'nm**3')},
    ):
        with pytest.raises(ArgumentError):
            topo.get_feature_shore_coverage(fid, **kw)
    with pytest.raises(ValueError):
        topo.get_feature_shore_coverage(next(i for i in topo if i != fid))
    topo[fid].region_ids = []
    with pytest.raises(ValueError):
        topo.get_feature_shore_coverage(fid)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_shore_partition_changes_across_three_tilings(backend, monkeypatch):
    from math import sqrt

    from tests.test_swept_volume import _three_tilings

    for topo, dry in _three_tilings(backend, monkeypatch):
        a, b = _parents(topo)
        rows = [topo.get_feature_shore_coverage(fid, depth=6) for fid in (a, b)]
        for row in rows:
            _check(topo, row['feature_id'], row)
            sizes = sorted(
                float(_interval(s['total'])[0]) for s in row['shores'].values()
            )
            # On the crossed mesh each parent sees one half of the dry
            # base triangle and the sloping face against the upper dry cell.
            expected = {0: [], 1: [1.0, 2 * sqrt(2)], 2: [2 * sqrt(2)] * 2}
            assert sizes == pytest.approx(expected[dry])
            assert _interval(row['total']) == pytest.approx((sum(expected[dry]),) * 2)
        if dry == 1:
            assert len(set(rows[0]['shores']) & set(rows[1]['shores'])) == 1


def test_inclusive_width_may_leave_coverage_undecided():
    _, data = _asymmetric()
    topo = _capture(data)
    (fid,) = _parents(topo)
    coarse = topo.get_feature_shore_coverage(
        fid, depth=0, max_width=puw.quantity(100.0, 'nm**2')
    )
    assert coarse['undecided']
    for pid in coarse['undecided']:
        measure = coarse['shores'][pid]['union']
        assert measure['status'] == 'bounded' and measure['area'] is None
        assert _interval(measure)[0] == 0 < _interval(measure)[1]
    refined = topo.get_feature_shore_coverage(fid, depth=0, refine_depth=10)
    assert set(coarse['undecided']) <= set(refined['refined'])
    assert not refined['undecided']
    assert _interval(coarse['union'])[0] <= _interval(refined['union'])[0]
    assert _interval(refined['union'])[1] <= _interval(coarse['union'])[1]
    _check(topo, fid, refined)
    with pytest.raises(ValueError, match='refine_depth'):
        topo.get_feature_shore_coverage(fid, depth=5, refine_depth=4)
    for invalid in (True, 19, -1):
        with pytest.raises(ArgumentError):
            topo.get_feature_shore_coverage(fid, refine_depth=invalid)


@_PASSAGES
def test_frozen_areas(case, radius, extra, both, local_only, neither):
    from hashlib import sha256
    from time import perf_counter, process_time

    from devtools.benchlab import passage_banks as passage
    from devtools.benchlab.shore_reach import _shore_inputs
    from tests.test_feature_local_beaches import _EXPECTED

    model, data, _, _ = passage._receive(case, radius, 'python')
    topo = _capture(data)
    (fid,) = _parents(topo)
    start, cpu = perf_counter(), process_time()
    row = topo.get_feature_shore_coverage(fid, refine_depth=17)
    print(
        case,
        radius,
        perf_counter() - start,
        process_time() - cpu,
        row['leaves'],
        row['refined'],
        flush=True,
    )
    for key in _FIELDS:
        print(key, [float(100 * x) for x in _interval(row[key])], flush=True)
    _check(topo, fid, row, individual=False)
    assert not row['undecided']
    pairs = {
        (r['wet_tetrahedron_id'], r['dry_tetrahedron_id']): r
        for r in row['shores'].values()
    }
    assert len(pairs) == len(row['shores']) == both + local_only + neither + len(extra)

    def reached(piece, k):
        lo, hi = _interval(piece[k])
        assert lo > 0 or hi == 0
        return lo > 0

    decisions = {}
    refined = set()
    additional = set()
    common = 0
    missed = F(0)
    for source, _, _, _, polygon in _shore_inputs(model, topo.dfnd):
        sid = source['dry_interface_id']
        piece = pairs.pop((source['neighbor_tetrahedron_id'], source['tetrahedron_id']))
        pid = piece['piece_id']
        assert set(polygon) == {tuple(map(F, x)) for x in piece['polygon_nm']}
        assert set(piece['local_region_ids']) == set(source['target_region_ids'])
        assert piece['depth'] == (17 if pid in row['refined'] else 12)
        if pid in row['refined']:
            refined.add(sid)
        local, remote = reached(piece, 'local'), reached(piece, 'remote')
        assert reached(piece, 'union') == (local or remote)
        assert reached(piece, 'overlap') == (local and remote)
        if local and remote:
            common += 1
            missed += _interval(piece['remote_only'])[0]
        if not local and remote:
            additional.add(sid)
            assert _interval(piece['union']) == _interval(piece['remote_only'])
        if len(piece['local_region_ids']) == 1:
            decisions[sid, piece['local_region_ids'][0]] = 'reached' if local else 'gap'
        else:
            # Recover both original decisions independently of their union.
            regions = topo.get_feature_local_beaches(fid, piece_id=pid)['shores'][pid][
                'regions'
            ]
            assert local and all(r['status'] == 'reached' for r in regions.values())
            for rid, decision in regions.items():
                decisions[sid, rid] = decision['status']
        if (case, radius, sid) == (passage.GROOVE, 2.2, 3):
            lo, hi = _interval(piece['union'])
            assert 0.079497 <= lo <= hi <= 0.083552
        if (case, radius, sid) == (passage.TUBE, 1.4, 1):
            lo, hi = _interval(piece['union'])
            assert 0.021907 <= lo <= hi <= 0.024781
    print('extra area on locally reached polygons', float(100 * missed), flush=True)
    assert missed > 0
    assert not pairs and common == both and additional == extra
    assert refined == (
        {3, 29, 37, 63} if case == passage.TUBE and radius == 1.2 else set()
    )
    assert (
        sha256(str(sorted(decisions.items())).encode()).hexdigest()
        == _EXPECTED[case, radius]
    )
