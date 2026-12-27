"""Challenge route ownership with the frozen side-arm pair and exact lattice shells."""

import pickle
from fractions import Fraction as F
from itertools import pairwise
from random import Random

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.chamber_atom_roles import _tube_model
from devtools.benchlab.route_chemistry import _profile, route_composition
from devtools.benchlab.side_arm_reference import fixture
from devtools.reference_validator.verify._interval import _exact, _sqrt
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


@pytest.mark.parametrize('case', ['original', 'offset', 'buried'])
def test_mixed_radii_exchange_ownership_beyond_the_center_bisectors(case):
    model, shift = _tube_model(case)
    topo = _capture(model)
    (parent,) = topo.get_features(by='type', value='channel')
    profiles = []
    for split in (False, True):
        row = route_composition(
            topo,
            parent.feature_id,
            _path([(-2, 0, 0), (2, 0, 0)], split),
            objective='axial',
            source_id=topo.input_context.source_id,
            label_source='middle ring',
            atom_labels={i: 'middle' for i in range(4, 8)},
        )
        assert row['clearance']['status'] == 'measured'
        (limiting,) = row['clearance']['limiting_positions']
        assert tuple(map(F, limiting['position_nm'])) == (shift, 0, 0)
        assert limiting['atom_indices'] == [4, 5, 6, 7]
        profiles.append(row['profile'])
    assert profiles[0] == profiles[1]
    profile = profiles[0]
    left, middle, right = profile['spans']
    assert [w['atom_indices'] for w in profile['spans']] == [
        tuple(range(i, i + 4)) for i in (0, 4, 8)
    ]
    assert (left['length_nm'] == right['length_nm']) == (shift == 0)
    assert middle['length_nm'] == profile['by_label_nm']['middle']
    # In the plane through the axis and any pair of corresponding atoms,
    # the switch is on a hyperbola with a=1/32 and y²=9/32.
    for side, end in ((left, -F(1, 2)), (right, F(1, 2))):
        c = abs(end - shift) / 2
        a = F(1, 32)
        squared = a**2 * (1 + F(9, 32) / (c**2 - a**2))
        lo, hi = side['length_nm']
        assert 0 < lo < hi < c
        assert (c - hi) ** 2 < squared < (c - lo) ** 2
    for lo, hi in (middle['length_nm'], profile['coverage']):
        assert lo > F(1, 2) and hi - lo < F(1, 10**12)
    _, first, neck, last, _ = profile['stations']
    assert first['atom_indices'] == tuple(range(8))
    assert last['atom_indices'] == tuple(range(4, 12))
    assert first['coverage'] == last['coverage'] == F(1, 2)
    assert first['position_nm'] is last['position_nm'] is None
    assert first['position_bounds_nm'][0][1] < -F(1, 4)
    assert last['position_bounds_nm'][0][0] > F(1, 4)
    assert [p for p in profile['stations'] if p['limiting']] == [neck]
    assert neck['position_nm'] == (shift, 0, 0)
    assert neck['atom_indices'] == tuple(range(4, 8))


def test_mixed_pair_has_two_switches_one_tangent_or_permanent_tie():
    path = [(-3, 0, 0), (3, 0, 0)]
    atoms = {1: ((0, 1, 0), F(1, 2)), 2: ((0, 2, 0), F(1))}
    result = _profile(path, atoms, {})
    assert [r['atom_indices'] for r in result['spans']] == [(2,), (1,), (2,)]
    lo, hi = result['by_atom_nm'][1]
    assert lo**2 < F(105, 4) < hi**2
    atoms[2] = ((0, 2, 0), F(3, 2))
    tangent = _profile(path, atoms, {2: 'known'})
    assert tangent['by_atom_nm'] == {1: (0, 0), 2: (6, 6)}
    assert tangent['stations'][1]['atom_indices'] == (1, 2)
    assert tangent['stations'][1]['limiting']
    atoms = {1: ((-1, 0, 0), F(1, 4)), 2: ((-2, 0, 0), F(5, 4))}
    same = _profile([(0, 0, 0), (2, 0, 0)], atoms, {})
    assert same['by_atom_nm'] == {1: (1, 1), 2: (1, 1)}
    assert len(same['spans']) == 1


def test_limiting_atoms_and_local_wall_can_be_disjoint_on_the_same_interval():
    model, _ = _tube_model('original')
    topo = _capture(model)
    (parent,) = topo.get_features(by='type', value='channel')
    path = _path([(-2, 0, 0), (2, 0, 0)])
    # Distance from the nearer end. The axial hyperbola switches before
    # the equal cross-sectional disk radii of the expanded atom pair.
    start, end = F(46, 256), F(47, 256)
    delta = (F(5, 16) + model.probe) ** 2 - (F(1, 4) + model.probe) ** 2
    assert (F(1, 4) - start) ** 2 < F(39, 7168)
    assert start < end < F(1, 4) - delta
    intervals = [(0, start, end), (0, 1 - end, 1 - start)]
    row = route_composition(
        topo,
        parent.feature_id,
        path,
        objective='axial',
        source_id=topo.input_context.source_id,
        atom_labels={i: 'middle' for i in range(4, 8)},
        label_source='middle ring',
    )
    middle = row['profile']['spans'][1]
    assert middle['atom_indices'] == (4, 5, 6, 7)
    cut = topo.get_feature_route_access(
        parent.feature_id,
        path,
        intervals=intervals,
        include_boundary=True,
        backend='python',
    )
    for i, ((_, lo, hi), slab) in enumerate(
        zip(intervals, cut['intervals'], strict=True)
    ):
        assert middle['start_nm'][1] < lo < hi < middle['end_nm'][0]
        assert slab['status'] == 'no_hull_access'
        parts = slab['boundary']['wall']['atoms']
        assert set(parts) == set(range(8 * i, 8 * i + 4))
        assert all(v['wall']['status'] == 'bounded' for v in parts.values())


def _nearest(atoms, position):
    distances = {
        j: _sqrt((x - position) ** 2 + y**2 + z**2, 256) - _exact(r)
        for j, ((x, y, z), r) in atoms.items()
    }
    minimum = min(d.upper for d in distances.values())
    return {j for j, d in distances.items() if d.lower <= minimum}


def test_three_radii_against_direct_distances_and_an_irrelevant_exchange():
    atoms = {
        42: ((-2, 2, 0), F(1)),
        24: ((2, 2, 0), F(1)),
        8: ((0, 1, 0), F(1, 4)),
        4: ((1, -1, 0), F(1, 2)),
        2: ((1, 1, 0), F(1, 2)),
    }
    row = _profile([(-3, 0, 0), (3, 0, 0)], atoms, {})
    assert [w['atom_indices'] for w in row['spans']] == [(42,), (8,), (2, 4), (24,)]
    assert row['by_atom_nm'][2] == row['by_atom_nm'][4]
    for i in range(1, 96):
        s = F(i, 16)
        observed = {
            j
            for w in row['spans']
            if w['start_nm'][0] <= s <= w['end_nm'][1]
            for j in w['atom_indices']
        }
        assert observed == _nearest(atoms, s - 3)


def test_mixed_radius_spans_against_direct_clearance_in_both_directions():
    rng = Random(151)
    path = [(-4, 0, 0), (4, 0, 0)]
    for _ in range(32):
        atoms = {}
        for i in range(15):
            # Keep all spheres strictly clear of the segment.
            xyz = (rng.randint(-32, 32), rng.randint(10, 26), rng.randint(-8, 8))
            atoms[i] = (tuple(F(x, 8) for x in xyz), F(rng.randint(1, 6), 8))
        forward = _profile(path, atoms, {})
        backward = _profile(path[::-1], atoms, {})
        assert [p['atom_indices'] for p in forward['stations']] == [
            p['atom_indices'] for p in reversed(backward['stations'])
        ]
        for i, (lo, hi) in forward['by_atom_nm'].items():
            a, b = backward['by_atom_nm'][i]
            assert max(a, lo) <= min(b, hi)
        for span in forward['spans']:
            start, end = span['start_nm'][1], span['end_nm'][0]
            for fraction in (F(1, 3), F(2, 3)):
                x = start + fraction * (end - start) - 4
                assert set(span['atom_indices']) == _nearest(atoms, x)


def test_distinct_unseparated_events_are_never_merged_as_a_tie():
    atoms = {
        1: ((-3, 4, 0), F(1)),
        2: ((3, 4, 0), F(1)),
        3: ((0, -6, 0), F(2) + F(1, 2**210)),
    }
    with pytest.raises(ArithmeticError, match='separating interval'):
        _profile([(-1, 0, 0), (1, 0, 0)], atoms, {})


@pytest.mark.parametrize('shift', [0, 1, 3])
def test_remote_classes_leave_the_point_tie_and_no_pairwise_search(monkeypatch, shift):
    from devtools.benchlab import route_envelope as sweep

    path = [(-3, 0, 0), (3, 0, 0)]
    atoms = {1: ((shift, 1, 0), F(1, 2)), 2: ((shift, 2, 0), F(3, 2))}
    baseline = _profile(path, atoms, {2: 'known'})
    calls = 0
    original = sweep._roots

    def count(*args):
        nonlocal calls
        calls += 1
        yield from original(*args)

    monkeypatch.setattr(sweep, '_roots', count)
    atoms.update({i: ((0, 10 + i, 0), F(i, 100)) for i in range(3, 25)})
    row = _profile(path, atoms, {2: 'known'})
    assert row['stations'] == baseline['stations']
    assert row['spans'] == baseline['spans']
    assert row['by_atom_nm'] == {1: (0, 0), 2: (6, 6)}
    assert calls <= len(atoms) - 1
