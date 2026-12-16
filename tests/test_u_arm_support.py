"""Disjoint volume and opening ownership across the two arms of a U."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import u_arm_support as study
from devtools.benchlab import u_section_reference as ref
from devtools.benchlab.corridor_bins import _check_sum, _validate, visits
from devtools.benchlab.probe_access_volumes import _sum, native_result
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _interval
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify._interval import _exact, _sqrt
from topomt.dfnd.api import _topography_from_dfnd_result

ARCHIVES = {
    'original': '2a273f9b499ce02c7d2e4a1193b4b705d4156d8643ed369f8eaa776c99de007b',
    'window': '763c01f782673ca9e9a786eea601f36c3acf1f29175021567704171bb0da6919',
}


def _archive(name):
    raw = (ref.CASE / f'arm_{name}_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == ARCHIVES[name]
    row = json.loads(gzip.decompress(raw))
    assert row['case'] == name and row['source_sha256'] == ref.RECEIPT
    assert (
        row['protocol_sha256']
        == sha256((ref.CASE / 'arm_protocol.md').read_bytes()).hexdigest()
    )
    assert row['section_protocol_sha256'] == ref.PROTOCOL
    return row


def _restore(rows):
    values = {}
    for name, row in rows.items():
        assert row['chords_nm'].keys() == row['walls'].keys()
        parts = {k: _interval(area) for k, area in row['walls'].items()}
        assert agree(_sum(parts.values()), _interval(row['wall']))
        values[name] = dict(
            walls=parts, **{k: _interval(row[k]) for k in ('wall', 'volume', 'hull')}
        )
    return values


@pytest.mark.parametrize('name', ref.CASES)
def test_saved_arm_volumes_recover_parent_atoms_and_checked_clipped_regions(name):
    row = _archive(name)
    assert row['below']['regions'] == 1 and row['above']['regions'] == 2
    assert row['above']['bits'] == 256
    after = row['above']['locations']
    assert after['left']['region'] != after['right']['region']
    if name == 'window':
        assert after['side']['region'] == after['right']['region']
    coarse, fine = (_restore(row[k]) for k in ('coarse', 'bins'))
    for key, r in coarse.items():
        _check_sum(r, [fine[k] for k in study.REFINED.get(key, (key,))])
    for field, bounds in row['whole'].items():
        for bins in (coarse, fine):
            assert agree(_sum(r[field] for r in bins.values()), _interval(bounds))
    study._check_arms(fine, row['above'])
    if name == 'window':
        wrong = json.loads(json.dumps(row['above']))
        wrong['locations']['left']['region'] = after['right']['region']
        with pytest.raises(ArithmeticError, match='left volume'):
            study._check_arms(fine, wrong)


@pytest.mark.parametrize('name', ref.CASES)
def test_current_route_reaches_the_two_top_mouths_and_retains_both_bends(name):
    row = _archive(name)
    model = ref.model(name)
    assert row['model'] == model.digest
    path = ref.path(model)
    anchors = {'left': path[0], 'right': path[-1]}
    if name == 'window':
        anchors['side'] = point([ref.SIDE, 0, F('0.75')])
    network, raw = native_result(model, backend='python')
    topo = _topography_from_dfnd_result(None, network, raw)
    observed = study._route(topo, model, path, anchors, study.divisions(model)[1])
    assert observed['family'] == row['family'] == 'channel'
    assert set(observed['mouths']) == set(row['mouths']) == set(anchors)
    assert row['route']['openings'] == [row['openings'][k] for k in ('left', 'right')]
    assert observed['route']['metrics'] == row['route']['metrics']
    assert observed['visits'] == row['visits']


def test_window_changes_the_right_arm_and_only_a_small_part_is_shared_in_plane():
    before, after = (_restore(_archive(name)['bins']) for name in ref.CASES)
    for suffix in ('', '_base', '_top'):
        left, right = 'left' + suffix, 'right' + suffix
        for key in ('volume', 'wall', 'hull'):
            assert agree(before[left][key], before[right][key])
        _check_sum(before[left], [after[left]])
        assert after[right]['volume'].lower > before[right]['volume'].upper
    for arm in ('left_top', 'right_top'):
        assert agree(before[arm]['hull'], after[arm]['hull'])
    for key in ('left', 'left_base', 'bridge'):
        assert after[key]['hull'] == _exact(0)
    model = ref.model('window')
    partial = study._window(model, after)
    assert partial == _archive('window')['window']
    total = _interval(partial['total_nm2'])
    # The cumulative area increases with height. Bracket the analytic
    # result using both outward endpoints of the original split root.
    low, high = [study.gap_area(model, F(z)) for z in ref.thresholds(model)['split']]
    assert _interval(partial['shared_lower_nm2']).upper < low.lower
    assert high.upper < _interval(partial['shared_upper_nm2']).lower
    assert (
        F('0.00809415')
        < low.lower / total.upper
        <= high.upper / total.lower
        < F('0.00809416')
    )
    assert agree(
        total,
        _interval(_archive('window')['whole']['hull'])
        - after['left_top']['hull']
        - after['right_top']['hull'],
    )


def test_same_bin_twice_and_order_reversal_on_bevels():
    source = ref.model('original')
    path = ref.path(source)
    cut = F('0.48')
    bins = {
        'bottom': Box(point([-1, -1, 0]), point([1, 1, cut])),
        'above': Box(point([-1, -1, cut]), point([1, 1, 2])),
    }
    bridge = _exact(F('0.78')) + _sqrt(2, 192) * _exact(F('0.06'))
    for route in (path, path[::-1]):
        rows = visits(source, route, bins)
        assert [r['bin'] for r in rows] == ['above', 'bottom', 'above']
        start, mid, end = rows
        assert agree(_interval(mid['length_nm']), bridge)
        assert agree(_interval(start['length_nm']), _interval(end['length_nm']))
        assert start['start_nm'] == ['0', '0']
        assert start['end_nm'] == mid['start_nm']
        assert mid['end_nm'] == end['start_nm']


def test_reject_empty_stationary_and_ambiguous_paths():
    source = ref.model('original')
    a, b = ref.path(source)[:2]
    with pytest.raises(ValueError, match='path'):
        visits(source, [a], {})
    with pytest.raises(ValueError, match='step'):
        visits(source, [b, b], {})
    below = Box(point([-1, -1, 0]), point([1, 0, 2]))
    above = Box(point([-1, 0, 0]), point([1, 1, 2]))
    with pytest.raises(ArithmeticError, match='ambiguous'):
        visits(source, [a, b], {'below': below, 'above': above})


@pytest.mark.parametrize('name', ref.CASES)
def test_tiling_keeps_both_visits_to_the_shared_layer(name):
    source = ref.model(name)
    path = ref.path(source)
    coarse, fine = study.divisions(source)
    for bins in (coarse, fine):
        _validate(bounding_box(source), bins.values())
    for name, children in study.REFINED.items():
        _validate(coarse[name], [fine[key] for key in children])
    labels = [
        'left_top',
        'left',
        'left_base',
        'strip',
        'low',
        'joint',
        'bridge',
        'joint',
        'low',
        'strip',
        'right_base',
        'right',
        'right_top',
    ]
    for points, order in ((path, labels), (path[::-1], labels[::-1])):
        rows = visits(source, points, fine)
        assert [r['bin'] for r in rows] == order
        assert set(order) == set(fine)
        assert agree(
            _interval(rows[6]['length_nm']),
            _exact(F('0.78')) + _sqrt(2, 192) * _exact(F('0.06')),
        )


def test_window_integration_is_limited_to_the_predeclared_gap():
    source = ref.model('window')
    lower, upper = study.LOW, study.HIGH
    s = ref.thresholds(source)['split']
    assert lower < F(s[0]) <= F(s[1]) < upper
    assert 0 < study.gap_area(source, lower).upper < study.gap_area(source, upper).lower
    with pytest.raises(ValueError, match='gap'):
        study.gap_area(source, F('0.75'))
    with pytest.raises(ValueError, match='window'):
        study.gap_area(ref.model('original'), lower)


def test_clipped_region_uses_the_requested_width_at_higher_arithmetic_precision():
    model = Model.from_spheres(
        [[0, 0, 0]], [0.25], 0.125, domain=Box(point([-1] * 3), point([1] * 3))
    )
    values = study._volumes(model, topology_certificate(model))
    assert values['bits'] >= 256
    (component,) = values['components']
    assert component['volume_nm3'] == values['volume_nm3']
    lo, hi = map(F, values['volume_nm3'])
    assert 7 < lo < hi < 8 and hi - lo <= F(1, 10**12)
