"""Keep the full opening, its plane intersection and local access distinct."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from statistics import median
from time import perf_counter

import pytest

from devtools.benchlab import route_escape_study as prior
from devtools.benchlab import section_opening_study as study
from devtools.benchlab import section_openings as filters
from devtools.benchlab.probe_access_volumes import native_data
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free

X = (1, 0, 0)
ZERO = point([0, 0, 0])


def test_maximum_on_the_cut_can_lie_between_carrier_corners():
    tri = tuple(point(q) for q in [[-1, -1, 0], [1, -1, 0], [0, 2, 0]])
    # Both ends of this chord matter. A tangent leaves no strict exit.
    part = (tri, ZERO, F(4))
    assert filters.witness([part], ZERO, X) is None
    assert filters.witness([(tri, ZERO, F(4) - F(1, 2**80))], ZERO, X) == tri[-1]
    for n in ((0, 0, 1), (0, 0, -3)):
        assert filters.witness([(tri, ZERO, F(3))], ZERO, n) == tri[-1]
    assert filters.witness([(tri, ZERO, F(1))], point([0, -1, 0]), (0, 2, 0)) == tri[1]
    assert filters.witness([(tri, ZERO, F(1))], point([1, 0, 0]), X) == tri[1]
    with pytest.raises(ValueError, match='normal'):
        filters.witness([part], ZERO, (0, 0, 0))


def test_all_pieces_compete_by_power_not_distance():
    first = tuple(point(q) for q in [[-1, -1, 0], [1, -1, 0], [0, 2, 0]])
    second = tuple(point(q) for q in [[-1, 3, 0], [1, 3, 0], [0, 4, 0]])
    parts = [(first, ZERO, F(1)), (second, ZERO, F(15))]
    assert filters.witness(parts, ZERO, X) == first[-1]
    assert filters.witness(parts[::-1], ZERO, (-5, 0, 0)) == first[-1]


def test_strict_channel_uses_physical_openings_and_keeps_exact_ties():
    model, _, _ = prior.inputs('four_arm_crossing')
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    ids = {o['id'] for o in graph['openings']}
    screen = filters.Sections(model, graph, ids)
    candidates = screen.carriers(ZERO, X)
    assert len(candidates) == 2
    hits = screen.points(ZERO, X)
    assert hits.keys() == candidates
    assert all(q[0] == 0 and point_is_free(model, q) for q in hits.values())
    p = point([F(1, 25), 0, 0])
    assert screen.carriers(p, X) == candidates
    assert screen.points(p, X) == {}
    assert screen.carriers(point([F(1, 4), 0, 0]), X) == candidates
    with pytest.raises(ValueError, match='opening'):
        filters.Sections(model, graph, ids | {99999})
    with pytest.raises(ValueError, match='normal'):
        screen.carriers(p, ZERO)


def test_displaced_branch_and_exact_tangency_keep_distinct_access_states():
    model, tips, trials = study.offset_fork()
    assert len(trials) == 20
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    ids = {k: prior._opening(graph, prior.locate(data, q)) for k, q in tips.items()}
    assert len(set(ids.values())) == 4
    screen = filters.Sections(model, graph, set(ids.values()))
    for t in trials:
        p = t['p']
        delta = abs(p[0] - F(1, 4))
        expected = delta <= F('0.032')
        targets = screen.points(p, X)
        assert set(targets) == ({ids['north'], ids['south']} if expected else set())
        for oid, q in targets.items():
            assert point_is_free(model, q) and q[0] == p[0]
            assert prior._opening(graph, prior.locate(data, q)) == oid
        hits = filters.paths(model, p, X)
        assert bool(hits) == expected
        for path in hits:
            assert prior._opening(graph, prior.locate(data, path[-1])) == ids['south']
            assert (path[0] == 'turn') == (delta >= F(1, 32) and p[2] == 0)
        for path in filters.paths(model, p, X, targets):
            assert path[-1] == targets[ids['south']]


def test_continuous_width_of_both_openings_and_wall_to_north():
    from devtools.benchlab.regional_volumes import agree
    from devtools.benchlab.route_enclosure import _projection_limits
    from devtools.reference_validator.verify._interval import _exact, _sqrt

    model, tips, _ = study.offset_fork()
    a, r = F(1, 4), F(7, 32)
    assert {atom.radius + model.probe for atom in model.atoms} == {r}
    assert (tips['north'][0], tips['south'][0]) == (a, a)
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    screen = filters.Sections(model, graph, {row['id'] for row in graph['openings']})
    middle = point([a, 0, 0])
    screen.points(middle, X)
    limit = (_exact(a) - _sqrt(2 * r * r - a * a, 128)) / _exact(2)
    for name in ('north', 'south'):
        oid = prior._opening(graph, prior.locate(data, tips[name]))
        low, high = _projection_limits(screen.parts[oid], middle, X)
        assert agree(high, limit) and agree(low, _exact(0) - limit)
        assert max(v.upper - v.lower for v in (low, high)) < F(1, 10**15)
    # A solid row across the north path covers all z in the two windows.
    assert max(abs(atom.center[2]) for atom in model.atoms) == a
    sites = {atom.center for atom in model.atoms}
    assert {(a, a, k * a) for k in (-1, 0, 1)} <= sites
    assert limit.upper**2 + (a / 2) ** 2 < r * r
    # The other arm has a clear line at z=|offset| up to the exact limit.
    assert all((a, k * a, 0) not in sites for k in range(-3, 1))
    assert a - r < limit.lower < limit.upper < F('0.034')


def test_aimed_turns_keep_paths_in_the_plane_and_stop_at_the_first_exit():
    model, tips, _ = study.offset_fork()
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    screen = filters.Sections(model, graph, {o['id'] for o in graph['openings']})
    p = point([F('0.282'), 0, 0])
    targets = screen.points(p, X)
    result = screen.connect(p, X, targets)
    south = prior._opening(graph, prior.locate(data, tips['south']))
    assert set(result) == {south}
    step, exit_point = result[south]
    assert step == (p[0], 0, F('0.032'))
    assert exit_point == targets[south]
    assert exit_point[1] == tips['south'][1]
    with pytest.raises(ValueError, match='plane'):
        screen.connect(p, (0, 1, 0), targets)
    with pytest.raises(ValueError, match='inside'):
        screen.connect(tips['north'], X, {})


DIGESTS = {
    'branched_tube_y': 'ee08d77da40debef568aec1b787311a2d8fe216148082867b7d8dfe0139e23ae',
    'curved_tube_120': '160b3247ce0e8ab6e860c4249994506177fb08412acf91cfcda9e675d2eff6bf',
    'four_arm_crossing': '628510cfcd1dc2f5b5bdf351e688b1d1f2a8b85e06e324d9d02dd7dd21727143',
    'paired_channel_junctions': '557e298fcbc98c0aaf171467f93c70e7c3020575e0b2f841d8f95ad8bc3459dd',
    'offset_fork': 'f6836879b04203afafb783a1ca38e0e283420c623da7d9b424afa6f5b6e7dc28',
}


@pytest.mark.parametrize(
    'name,totals',
    [
        (prior.BEND, (36, 6, 3, 3, 2, 2, 3)),
        (prior.Y, (8, 5, 1, 1, 1, 1, 1)),
        ('four_arm_crossing', (15, 30, 22, 22, 18, 22, 18)),
        ('paired_channel_junctions', (28, 28, 20, 20, 16, 20, 16)),
        ('offset_fork', (20, 38, 28, 14, 10, 14, 12)),
    ],
)
def test_preserve_all_support_and_check_aimed_paths(name, totals):
    saved = prior._read(study.FOLDER / f'{name}.json.gz', DIGESTS[name])
    assert (
        saved['protocol_sha256']
        == study.PROTOCOL
        == sha256(study.PLAN.read_bytes()).hexdigest()
    )
    assert saved['source_sha256'] == study.DIGESTS.get(name, study.FORK)
    assert {'dfnd', 'geometry'} <= {
        r['context']['method'] for r in saved['scientific_attribution']['references']
    }
    model, _, trials = (
        study.offset_fork() if name == 'offset_fork' else prior.inputs(name)
    )
    data, public = prior._receive(name, model, 'python')
    assert model.digest == saved['model_sha256'] and public == saved['public']
    ids = set(saved['openings'].values())
    rows = saved['rows']
    counts = [
        sum(len(r[k]) for r in rows) for k in ('carriers', 'present', 'reachable')
    ]
    for kinds in (('axis',), ('axis', 'turn'), ('target',)):
        counts.append(
            sum(
                len({v['opening'] for v in r['visits'] if v['kind'] in kinds})
                for r in rows
            )
        )
    assert (len(rows), *counts) == totals
    times = []
    for _ in range(4):
        begin = perf_counter()
        screen = filters.Sections(model, data.dfn.region_graph, ids)
        results = []
        for t in trials:
            p, n = t['p'], t['n']
            targets = screen.points(p, n)
            found = screen.connect(p, n, targets) if targets else {}
            results.append((targets, found))
        times.append(perf_counter() - begin)
    print(name, 'targeted ms', round(1000 * median(times), 3))
    for row, t, (targets, found) in zip(rows, trials, results, strict=True):
        p, n = t['p'], t['n']
        assert prior._decode(row['position_nm']) == p and tuple(row['normal']) == n
        assert set(row['terminals']) == {saved['openings'][k] for k in t['pair']}
        assert screen.carriers(p, n) == set(row['carriers'])
        assert targets == {
            v['opening']: prior._decode(v['point_nm']) for v in row['points']
        }
        reachable = set(row['reachable'])
        assert (
            reachable
            <= targets.keys()
            == set(row['present'])
            <= set(row['carriers'])
            <= ids
        )
        assert {v['opening'] for v in row['visits']} == reachable
        assert set(found) == reachable
        for oid, path in found.items():
            assert path[-1] == targets[oid]
            assert all(filters._level(q, n) == filters._level(p, n) for q in path)
            assert all(segment_is_free(model, a, b) for a, b in pairwise((p, *path)))
            assert study._locate(data, path[-1]) == oid
        if name == 'offset_fork' and targets:
            assert reachable == {saved['openings']['south']}
            assert targets.keys() - reachable == {saved['openings']['north']}
