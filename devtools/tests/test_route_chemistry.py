"""Challenge route ownership with the frozen side-arm pair and exact lattice shells."""

import pickle
from fractions import Fraction as F
from itertools import pairwise

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.chamber_atom_roles import _tube_model
from devtools.benchlab.route_chemistry import _profile, route_composition
from devtools.benchlab.side_arm_reference import fixture
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw

STEP = F(1, 4)


@pytest.fixture(scope='module', params=('blind', 'rejoined'))
def control(request):
    model, cfg, _ = fixture(request.param)
    topo = _capture(model)
    (parent,) = topo.get_features(by='type', value='channel')
    west, east = (cfg['anchors'][k] for k in ('west', 'east'))
    paths = {
        'direct': [west, east],
        'return': [west, *cfg['side_path'], east],
        'distal': [west, *cfg['side_path'][:-1]],
    }
    return request.param, model, topo, parent.feature_id, paths


def _path(sites, split=False):
    result = [sites[0]]
    for a, b in pairwise(sites):
        if split:
            result.extend(
                [x + t * (y - x) for x, y in zip(a, b)]
                for t in (F(1, 8), F(1, 2), F(3, 4))
            )
        result.append(b)
    return puw.quantity([[F(x) * STEP for x in p] for p in result], 'nm')


def _read(control, name, *, split=False, reverse=False, **options):
    _, model, topo, fid, paths = control
    sites = paths[name]
    labels: dict[int, str | None] = {a.source_id: 'other' for a in model.atoms}
    labels.update({80: 'side', 76: 'pillar', 95: None})
    args = dict(
        objective=name,
        source_id=topo.input_context.source_id,
        label_source='Authored lattice markers',
        atom_labels=labels,
    )
    args.update(options)
    return route_composition(
        topo, fid, _path(sites[::-1] if reverse else sites, split), **args
    )


def _shell(model, position, squared):
    return tuple(
        a.source_id
        for a in model.atoms
        if sum((x - y) ** 2 for x, y in zip(a.center, position)) == squared
    )


@pytest.mark.parametrize('name', ['direct', 'return', 'distal'])
def test_every_half_step_and_all_minima_on_the_same_route(control, name):
    state, model, _, _, paths = control
    points = [tuple(x * STEP for x in site) for site in paths[name]]
    viable = all(segment_is_free(model, a, b) for a, b in pairwise(points))
    assert viable == (name != 'return' or state == 'rejoined')
    result = _read(control, name)
    resampled = _read(control, name, split=True)
    assert result['profile'] == resampled['profile']
    assert result['objective'] == name
    row = result['clearance']
    if not viable:
        assert row['reason'] == resampled['clearance']['reason'] == 'blocked_route'
        assert result['profile'] is None
        return
    assert row['status'] == 'measured'
    entrances, exits = row['endpoint_opening_ids']
    assert len(entrances) == 1
    assert len(exits) == int(name != 'distal')
    assert set(entrances).isdisjoint(exits)

    # Every vacant lattice site has an occupied neighbor one step above it.
    # At each half step the nearest shell lies at squared distance 5/4.
    expected = [points[0]]
    for a, b in pairwise(points):
        count = int(sum(abs(x - y) for x, y in zip(a, b)) * 2 / STEP)
        for i in range(1, count + 1):
            expected.append(tuple(x + F(i, count) * (y - x) for x, y in zip(a, b)))
    profile = result['profile']
    expected_count = {'direct': 26, 'distal': 24, 'return': 38}[name] + int(
        state == 'blind'
    )
    assert sum(lo > 0 for lo, _ in profile['by_atom_nm'].values()) == expected_count
    if name == 'return':
        assert profile['coverage'] == (F(23, 24),) * 2
        assert profile['by_label_nm']['pillar'] == (F(3, 16),) * 2
    stations = profile['stations']
    assert len(stations) == len(expected)
    for i, (point, sample) in enumerate(zip(expected, stations, strict=True)):
        assert sample['arc_nm'] == (i * STEP / 2,) * 2
        assert sample['position_nm'] == point
        squared = STEP**2 * (F(5, 4) if i % 2 else 1)
        assert sample['atom_indices'] == _shell(model, point, squared)
        lo, hi = sample['clearance_nm']
        assert (lo + F(1, 8)) ** 2 <= squared <= (hi + F(1, 8)) ** 2
        assert sample['limiting'] == (i % 2 == 0)
    for public in (row, resampled['clearance']):
        assert [
            (tuple(map(F, p['position_nm'])), tuple(p['atom_indices']))
            for p in public['limiting_positions']
        ] == [(e['position_nm'], e['atom_indices']) for e in stations[::2]]

    # The open half edges have constant owners. At their midpoints the
    # transverse distance is one step and the axial distance a quarter step.
    for i, (a, b) in enumerate(pairwise(expected)):
        middle = tuple((x + y) / 2 for x, y in zip(a, b))
        s = (2 * i + 1) * STEP / 4
        (span,) = [w for w in profile['spans'] if w['start_nm'][1] < s < w['end_nm'][0]]
        assert span['atom_indices'] == _shell(model, middle, F(17, 16) * STEP**2)
    assert profile['length_nm'] == ((len(expected) - 1) * STEP / 2,) * 2
    assert sum(w['length_nm'][0] for w in profile['spans']) == profile['length_nm'][0]


def test_whole_wall_cannot_assign_a_local_route_or_fill_an_unknown(control):
    state, _, topo, fid, _ = control
    wall = topo.get_feature_wall_profile(fid)
    assert len(wall.wall_atom_indices) == (40 if state == 'blind' else 41)
    assert {76, 80, 95} <= set(wall.wall_atom_indices)
    direct = _read(control, 'direct')
    assert direct['source_id'] == wall.source_id
    main = direct['profile']
    assert len(main['spans']) == 7
    assert main['by_label_nm']['side'] == (0, 0)
    assert main['by_label_nm']['pillar'] == (F(1, 16),) * 2
    assert 80 not in main['by_atom_nm']
    assert (97 in main['by_atom_nm']) == (state == 'blind')
    gate = main['spans'][4]
    assert gate['missing'] == (95,)
    count = 4 if state == 'blind' else 3
    assert gate['coverage'] == F(count - 1, count)
    assert main['unknown_nm'] == (STEP / count,) * 2
    assert main['coverage'] == (1 - F(1, 6 * count),) * 2
    side = _read(control, 'distal')['profile']
    assert side['by_label_nm']['side'] == (F(1, 16),) * 2
    assert side['coverage'] == (1, 1)
    # Atom 121 faces the distal endpoint from beyond it. It ties there but
    # never controls an open interval of the approach.
    assert 121 in side['stations'][-1]['atom_indices']
    assert side['by_atom_nm'][121] == (0, 0)


def test_reverse_and_retrace_keep_distinct_visits(control):
    _, _, _, _, paths = control
    forward = _read(control, 'distal')['profile']
    reverse = _read(control, 'distal', reverse=True)['profile']
    assert reverse['by_atom_nm'] == forward['by_atom_nm']
    sites = paths['distal']
    back = _read((*control[:-1], {'back': sites + sites[-2::-1]}), 'back')['profile']
    assert back['length_nm'] == (3, 3)
    assert back['by_label_nm']['side'] == (F(1, 8),) * 2
    assert len(back['stations']) == 2 * len(forward['stations']) - 1


def test_missing_annotations_and_source_guard(control):
    missing = _read(control, 'direct', atom_labels={})['profile']
    assert missing['coverage'] == (0, 0)
    assert missing['by_label_nm'] == {}
    assert missing['length_nm'] == missing['unknown_nm']
    with pytest.raises(ValueError, match='source'):
        _read(control, 'direct', source_id='different')
    with pytest.raises(ValueError, match='selected'):
        _read(control, 'direct', atom_labels={73: 'vacancy'})


def test_historical_composition_keeps_both_attributions(control):
    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('arm'), ackredit.capture('markers') as recorder:
        result = _read(control, 'direct')
    assert recorder.attribution.to_dict()['items']
    with ackredit.session('arm'), ackredit.capture('saved') as archived:
        copy = pickle.loads(pickle.dumps(result))
        for row in (copy, copy['clearance']):
            credit = tpm.get_attribution(row)
            assert credit is not None and credit['references']
        assert copy['profile'] == result['profile']
    assert not archived.attribution.to_dict()['items']


def test_an_interior_tie_at_one_point_leaves_length_fully_annotated():
    # At x=0 all three sites are five units away. The third loses on
    # both sides, even though its projection is exactly the crossing.
    atoms = {
        9: ((-3, 4, 0), F(1)),
        4: ((3, 4, 0), F(1)),
        3: ((0, -5, 0), F(1)),
    }
    row = _profile([(-1, 0, 0), (1, 0, 0)], atoms, {9: 'A', 4: 'B'})
    assert row['by_atom_nm'] == {9: (1, 1), 4: (1, 1), 3: (0, 0)}
    assert row['coverage'] == (1, 1)
    _, center, _ = row['stations']
    assert center['by_label'] == {'A': (9,), 'B': (4,)}
    assert center['missing'] == (3,)
    assert center['coverage'] == F(2, 3)
    assert center['clearance_nm'] == (4, 4)
    assert not center['limiting']


def test_diagonal_displacement_has_outward_distance_and_fraction_bounds():
    atoms = {4: ((0, 0, 2), F(1)), 2: ((1, 1, 2), F(1))}
    row = _profile([(0, 0, 0), (1, 1, 0)], atoms, {4: 'A'})
    lo, hi = row['length_nm']
    assert lo**2 < 2 < hi**2
    a, b = row['coverage']
    assert a <= F(1, 2) <= b
    assert b - a < F(1, 10**12)


def test_mixed_radii_do_not_use_nearest_center_as_nearest_surface():
    model, _ = _tube_model('original')
    topo = _capture(model)
    (parent,) = topo.get_features(by='type', value='channel')
    path = _path([(-2, 0, 0), (2, 0, 0)])
    assert (
        topo.get_feature_route_clearance(parent.feature_id, path)['status']
        == 'measured'
    )
    with pytest.raises(ValueError, match='equal atom radii'):
        route_composition(
            topo,
            parent.feature_id,
            path,
            objective='axial',
            source_id=topo.input_context.source_id,
            label_source='missing',
            atom_labels={},
        )
