"""Test physical ownership, subdivision and projection of the four-ring throat."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import throat_volumes as study
from devtools.benchlab.junction_profile_study import log_volume_ratio
from devtools.reference_validator.verify._interval import _exact, _Interval


def _frozen():
    archive = study._read(
        study.CASE / 'throat_volumes_v1.json.gz',
        '117ab97250e591b974397cc1aceec56a99e8c099f5fc44f9985023dc687d9b14',
    )
    assert archive['schema'] == 'topomt.benchlab.throat-volumes/1'
    assert archive['protocol_sha256'] == study.PROTOCOL
    assert archive['search_sha256'] == study.SEARCH
    assert F(archive['plane_nm']) == study.PLANE
    return archive['cases']


def test_stored_bounds_keep_the_tiny_wet_region_positive():
    # Node 13 in the 20-site narrow tube at the upper endpoint has
    # about 2.11e-30 nm³. A 96-bit grid loses its positive lower bound.
    original = _Interval(F(21117, 10**34), F(21118, 10**34))
    lo, hi = map(F, study._save(original))
    assert 0 < lo <= original.lower <= original.upper <= hi


def test_no_assignment_by_one_witness_or_by_roundoff():
    for value in (_exact(0), _Interval(F(0), F(1, 10**12))):
        with pytest.raises(ArithmeticError, match='positive'):
            study.side_volume(value, occupied=True)
    with pytest.raises(ArithmeticError, match='empty'):
        study.side_volume(_exact(1), occupied=False)
    # Geometry proves emptiness. An interval containing zero alone cannot.
    assert study.side_volume(_Interval(F(0), F(1, 10**12)), occupied=False) == _exact(0)


def test_all_routes_need_one_common_volume():
    with pytest.raises(ArithmeticError, match='common'):
        study.common(
            _exact(1), _Interval(F(1), F(1) + F(1, 10**12)), _exact(F(1) + F(1, 10**12))
        )
    with pytest.raises(ArithmeticError, match='precision'):
        study.common(_Interval(F(0), F(1)))


def test_reject_reversed_terminal_assignment():
    with pytest.raises(ValueError, match='terminal'):
        study.check_terminals(
            {'left': {0, 1}, 'right': {2}}, {'left': {2}, 'right': {0}}
        )


def test_selection_error_separates_excess_and_unavoidable_volume():
    left = {0: _exact(5), 1: _exact(1), 2: _exact(0)}
    right = {0: _exact(0), 1: _exact(2), 2: _exact(5)}
    row = study.score(left, right, [0, 1], 'example')
    assert row['minimum_union_error'] == ['1', '1']
    assert row['symmetric_difference'] == ['2', '2']
    assert row['above_minimum'] == ['1', '1']


def test_open_parent_has_two_positive_contributions_on_one_mesh():
    source = study.sources()['narrow_interval']
    rows = study.pair('narrow_interval', source, only_start=True)
    original = rows['meshes']['16']['states']['start']
    changed = rows['meshes']['20']['states']['start']
    assert original['crossing'] == []
    assert len(changed['crossing']) == 1
    node = str(changed['crossing'][0])
    assert all(F(changed['nodes_nm3'][side][node][0]) > 0 for side in ('left', 'right'))
    assert len(changed['selections']) == 2
    assert all(F(v['minimum_union_error'][0]) > 0 for v in changed['selections'])
    assert original['selections'][0]['minimum_union_error'] == ['0', '0']
    assert rows['scientific_attribution']['references']
    frozen = _frozen()['narrow_interval']['meshes']
    assert original == frozen['16']['states']['start']
    assert changed == frozen['20']['states']['start']


@pytest.mark.parametrize('name', ['narrow_interval', 'throat_first'])
def test_physical_volume_survives_subdivision_but_the_best_node_cut_changes(name):
    case = _frozen()[name]
    prediction = study.sources()[name]['paired']['prediction']
    probes = [prediction['samples'][0]['probe_nm'], *prediction['bounds']]
    for k, probe in zip(study.STATES, probes, strict=True):
        assert case['probes_nm'][k] == probe
        rows = [case['meshes'][m]['states'][k] for m in ('16', '20')]
        assert study.reconcile(rows) == case['agreement'][k]
        weights = case['agreement'][k]['weights']
        total = sum((study._interval(v) for v in weights.values()), _exact(0))
        assert total.lower <= 1 <= total.upper
        for mesh, row in zip(('16', '20'), rows, strict=True):
            proof = row['reference']
            assert proof['whole']['regions'] == 1 + (k == 'upper')
            assert proof['whole']['openings'] == 2
            for side in study.SIDES:
                assert proof[side]['regions'] == 1
                assert proof[side]['openings'] == 2 - (k == 'upper')
            crossing = mesh == '20' and k != 'upper'
            assert row['crossing'] == ([7] if crossing else [])
            parts = row['nodes_nm3']
            floor = [
                sum(min(F(parts[s][i][j]) for s in study.SIDES) for i in parts['whole'])
                for j in (0, 1)
            ]
            assert floor[0] > 0 if crossing else floor == [0, 0]
            cuts = row['selections']
            assert [c['central_choice'] for c in cuts] == (
                ['left', 'right'] if crossing else [None]
            )
            for cut in cuts:
                assert list(map(F, cut['minimum_union_error'])) == floor
                assert all(cut['connected'].values())
                assert set(row['terminals']['left']) <= set(cut['left'])
                assert set(row['terminals']['right']).isdisjoint(cut['left'])
                assert F(cut['above_minimum'][0]) == 0
                assert F(cut['above_minimum'][1]) <= study.LIMIT

    mesh20 = case['meshes']['20']
    lineage = mesh20['lineage']
    first = dict(lineage['lower_to_start'])
    assert dict(lineage['direct']) == {
        i: first[p] for i, p in lineage['upper_to_lower']
    }
    assert [i for i, p in lineage['direct'] if p == 7] == [7, 8]
    upper = mesh20['states']['upper']
    for i, side in [('7', 'left'), ('8', 'right')]:
        assert upper['carriers'][i] == [16, 17, 18, 19]
        assert F(upper['nodes_nm3'][side][i][0]) > 0
        assert (int(i) in upper['selections'][0]['left']) == (side == 'left')
    for losses in lineage['losses_nm3'].values():
        assert all(F(v[0]) > 0 for v in losses.values())


def test_whole_node_ownership_fails_conservation_and_cross_mesh_agreement():
    case = _frozen()['narrow_interval']
    rows = [case['meshes'][m]['states']['start'] for m in ('16', '20')]
    parts = rows[1]['nodes_nm3']
    parts['right']['7'] = ['0', '0']
    with pytest.raises(ArithmeticError, match='common'):
        study.reconcile(rows)
    parts['left']['7'] = parts['whole']['7']
    with pytest.raises(ArithmeticError, match='common'):
        study.reconcile(rows)


def test_prepared_log_ratio_agrees_across_meshes_and_independent_rooms():
    for case in _frozen().values():
        for k, agreed in case['agreement'].items():
            # ln(V_right/V_left) is (F_left - F_right) / kBT.
            def bounds(data):
                right, left = [study._interval(data[s]) for s in ('right', 'left')]
                return tuple(map(F, log_volume_ratio(right, left)))

            estimates = [bounds(agreed['weights'])]
            for mesh in case['meshes'].values():
                row = mesh['states'][k]
                estimates.append(bounds(row['totals_nm3']))
                estimates.append(
                    bounds({s: row['reference'][s]['volume_nm3'] for s in study.SIDES})
                )
            assert (
                0 < max(lo for lo, hi in estimates) <= min(hi for lo, hi in estimates)
            )
