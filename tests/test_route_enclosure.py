"""Recover axial enclosure without giving the estimator the construction axis."""

import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import route_enclosure as route
from devtools.benchlab import route_enclosure_study as study
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.square_window_native import reference
from devtools.benchlab.square_window_reference import VARIANTS, model
from devtools.reference_validator.model import Atom, Box, Model, point
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('name,exits', [('two_gaps', 4), ('obstructed_rays', 3)])
def test_independent_additional_controls(name, exits):
    row = study.control_reference(name)
    assert row['regions'] == 1 and row['openings'] == exits
    assert row['locations']['entry']['opening'] != row['locations']['exit']['opening']
    if name == 'two_gaps':
        assert len({p['opening'] for p in row['locations'].values()}) == 4
    else:
        assert row['normal_clear'] == [False] * 4
        assert row['diagonal_clear'] == [True] * 4


def test_tangent_keeps_an_interruption_and_overlaps_count_once():
    t = F(1, 2)
    assert route._union([(0, t), (t, 1)]) == [(0, t), (t, 1)]
    assert route._union([(0, t), (t, 1), (t / 2, 2 * t)]) == [(0, 1)]
    assert list(route._gaps([(t, t)])) == [(0, t), (t, 1)]


def test_one_tangency_splits_the_sweep_even_when_it_costs_no_length():
    start = point([0, 0, 0])
    atom = Atom(0, point([0.25, 0.125, 0.5]), F(1, 16))
    source = Model((atom,), F(1, 16), Box(start, point([1, 1, 1])), '0' * 64)
    spans = route._clear_spans(source, start, point([0, 0, 1]), point([1, 0, 0]))
    assert spans == [(0, F(1, 2)), (F(1, 2), 1)]


def test_equal_axes_do_not_select_a_preferred_direction():
    full = model('extension_0')
    atoms = tuple(
        replace(a, center=point([*a.center[:2], 0.35 if a.center[2] else 0]))
        for a in full.atoms
    )
    source = replace(full, atoms=atoms, domain=Box(atoms[0].center, atoms[-1].center))
    source = source.with_center_hull()
    with pytest.raises(ValueError, match='unique longest'):
        route.profile(source, native_data(source, backend='python'))


def _compare(row, expected):
    for name in ('entry_nm', 'exit_nm', 'closed_nm'):
        low, high = map(F, row[name])
        a, b = map(F, expected[name])
        assert low <= b and a <= high
        assert 0 <= high - low <= F('1e-11')


@pytest.mark.parametrize('variant', VARIANTS)
def test_recover_profile_without_layer_or_axis_hints(variant):
    source = model(variant)
    result = route.profile(source, native_data(source, backend='python'))
    ref = reference()['profiles'][variant]
    for key in ('normals', 'with_corners'):
        row = result[key]
        _compare(row, ref['profile'])
        assert row['midpoint'] == (
            'escape' if ref['profile']['midpoint_lateral_exit'] else 'enclosed'
        )
        assert len(row['by_opening']) == ref['physical']['openings'] - 2
    assert len(result['terminals']) == 2
    assert len(result['projected']) == len(result['with_corners']['by_opening'])


def test_opening_span_does_not_erase_an_interior_bridge():
    source = study.control('two_gaps')
    result = route.profile(source, native_data(source, backend='python'))
    assert len(result['projected']) == 2
    spans = result['enclosed_t']
    assert len(spans) == 3
    a, b = map(F, spans[1])
    h2 = (F(0.188) + F(0.04)) ** 2 - F(0.175) ** 2
    estimate = ((b - a) * F(3, 2) - F(3, 16)) / 2
    assert 0 < estimate and 0 <= h2 - estimate**2 < F('1e-12')


def test_missing_directions_cannot_certify_a_wall():
    source = study.control('obstructed_rays')
    result = route.profile(source, native_data(source, backend='python'))
    first, second = result['normals'], result['with_corners']
    assert first['midpoint'] == 'unresolved'
    gaps = [tuple(map(F, pair)) for pair in first['unresolved_t']]
    ((left, right),) = [(a, b) for a, b in gaps if a < F(1, 2) < b]
    half_width = (F(0.04) + F(0.01)) * F(2, 3)
    assert left + right == 1
    assert 0 <= right - F(1, 2) - half_width <= F(1, 2**128)
    lo, hi = map(F, first['closed_nm'])
    assert abs(hi - lo - F('0.1')) < F('1e-11')
    assert second['midpoint'] == 'escape'
    _compare(second, reference()['profiles']['extension_0']['profile'])


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('variant', ['extension_0', 'extension_6', 'two_gaps'])
def test_route_exits_follow_their_public_opening(variant, backend):
    ref = study.expected(variant)
    row, credit = study.observe(variant, ref, backend)
    assert set(row['openings']) == set(ref['physical']['incidence']['REG-1'])
    seen = row['profile']['with_corners']['by_opening']
    assert set(seen) == {str(w['opening']) for w in row['profile']['segments']}
    for rid, link in row['openings'].items():
        terminal = rid in {
            ref['physical']['locations'][k]['opening'] for k in ('entry', 'exit')
        }
        assert (str(link['id']) in seen) != terminal
        assert link['patches']
        assert (link['mouth'] is None) == (row['parent'] == 'percolating')
    assert 'dfnd' in {x['context']['method'] for x in credit['references']}


def test_wrong_lateral_correspondence_fails_even_with_the_same_total_length():
    row = study.expected('two_gaps')
    loc = row['physical']['locations']
    loc['first'], loc['second'] = loc['second'], loc['first']
    with pytest.raises(ValueError, match='lateral'):
        study.observe('two_gaps', row, 'python')


def test_saved_intervals_and_direction_ownership():
    path = study.PROTOCOL.parents[1] / 'evidence/dfnd_route_enclosure_v1.json.gz'
    raw = path.read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '25c6d3981ba80b19feb73c69a0b3e3884340e394c075fe8e9b5a39bb13602aac'
    )
    record = json.loads(gzip.decompress(raw))
    assert record['schema'] == 'topomt.benchlab.route-enclosure/1'
    assert record['protocol_sha256'] == study.DIGEST
    assert record['reference_sha256'] == study.native.REFERENCE
    rows = record['profiles']
    assert set(rows) == set(VARIANTS) | set(study.CONTROLS)
    assert sum(len(r['openings']) for r in rows.values()) == 36
    assert sum(len(r['profile']['segments']) for r in rows.values()) == 88
    expected = reference()['profiles'] | record['controls']
    for variant, row in rows.items():
        credit = record['scientific_attribution'][variant]
        assert set(credit) == {'python', 'rust'}
        mapping = {rid: o['id'] for rid, o in row['openings'].items()}
        study._compare(row['profile'], expected[variant], mapping)
        if variant != 'obstructed_rays':
            _compare(row['profile']['normals'], expected[variant]['profile'])

    # All four apertures have the same axial extent. Only a spatial
    # endpoint check can detect exchanging the destinations here.
    row = rows['extension_6']
    mapping = {rid: o['id'] for rid, o in row['openings'].items()}
    projected = row['profile']['projected']
    assert len(projected) == 4 and len(set(map(tuple, projected.values()))) == 1
    segments = row['profile']['segments']
    physical = expected['extension_6']['physical']
    source = model('extension_6')
    study._check_segments(source, segments, physical, mapping)
    segments[0]['opening'], segments[1]['opening'] = (
        segments[1]['opening'],
        segments[0]['opening'],
    )
    with pytest.raises(ValueError, match='lateral outlet'):
        study._check_segments(source, segments, physical, mapping)
