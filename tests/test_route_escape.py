"""Check the actual first crossing of a transverse ray, including strict contact."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import route_escape as rays
from devtools.benchlab import route_escape_study as study
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free

BOX = Box(point([-1] * 3), point([1] * 3))
ZERO = point([0] * 3)


def test_secant_sign_scale_roll_and_projected_directions():
    p = point([1, 2, 3])
    q = point([2, 4, 8])
    for n in ((1, 2, 0), (-7, -14, 0)):
        assert set(rays.frame(n)) == {(-2, 1, 0), (2, -1, 0), (0, 0, 1), (0, 0, -1)}
        assert rays.projected(p, n, q) == (0, 0, 1)
    assert rays.projected(p, (1, 2, 5), q) is None
    with pytest.raises(ValueError):
        rays.frame((0, 0, 0))


def test_ray_stops_at_hull_and_rejects_exact_tangency():
    def scan(center, radius):
        model = Model.from_spheres([center], [radius], 0, domain=BOX)
        return rays.Station(model, ZERO)

    # A center near the corner projects beyond the first exit on this ray.
    r = scan((1, 1, 0), F(12, 25))
    assert r.shoot((2, 1, 0)) == point([1, F(1, 2), 0])
    assert r.shoot((1, 1, 0)) is None
    assert r.shoot((-3, -3, 0)) == point([-1, -1, 0])
    for center in ((1, F(1, 2), 0), (F(1, 2), F(1, 2), 0)):
        assert scan(center, F(1, 2)).shoot((1, 0, 0)) is None
        assert scan(center, F(1, 2) - F(1, 2**80)).shoot((1, 0, 0)) == point([1, 0, 0])
    with pytest.raises(ValueError):
        r.shoot((0, 0, 0))
    with pytest.raises(ValueError):
        scan((0, 0, 1), 1)
    with pytest.raises(ValueError):
        rays.Station(r.model, point([1, 0, 0]))


def test_patch_witness_predictions_do_not_set_the_destination():
    model = Model.from_spheres([(1, 1, 0)], [F(1, 4)], 0, domain=BOX)
    row = rays.candidates(
        model,
        ZERO,
        (0, 0, 1),
        {3: point([1, 0, 1]), 7: point([0, 0, 1]), 8: point([1, 0, 0])},
    )
    assert row['skipped'] == [7]
    assert len(row['rays']) == 4
    (hit,) = [r for r in row['rays'] if r['patches']]
    assert hit['frame'] and hit['patches'] == [3, 8]
    assert hit['exit_nm'] == ['1', '0', '0']
    assert 'opening' not in hit


@pytest.mark.parametrize('name', sorted(study.DIGESTS))
def test_center_ray_misses_a_connected_side_passage(name):
    model, _, trials = study.inputs(name)
    assert len(trials) == (15 if name == 'four_arm_crossing' else 28)
    for t in trials:
        if abs(t.get('offset', 0)) != 32 or t['p'][2]:
            continue
        p = t['p']
        q = (p[0], p[1], F(1, 50))
        assert segment_is_free(model, p, q)
        straight = rays.Station(model, p)
        raised = rays.Station(model, q)
        d = (0, 1 if p[0] < F(1, 8) else -1, 0)
        assert straight.shoot(d) is None
        end = raised.shoot(d)
        assert end and segment_is_free(model, q, end)


def test_actual_crossing_controls_ownership_and_role():
    row = {
        'rays': [
            dict(exit_nm=None, frame=True, patches=[]),
            dict(exit_nm=['0', '1', '0'], frame=True, patches=[3]),
            dict(exit_nm=['1', '0', '0'], frame=False, patches=[4]),
        ]
    }
    observed = study.assign(row, {(0, 1, 0): 2, (1, 0, 0): 1}, [1, 3])
    assert observed == dict(frame=[2], projected=[1, 2], terminal=[1], side=[2])
    with pytest.raises(ValueError):
        study.assign(row, {}, [1, 3])


DIGESTS = {
    'four_arm_crossing': '455e7686b450d1f7bace17dd4e62cbaf8b8e8c03fc14180ccd1e1ab8d4c2ebe5',
    'paired_channel_junctions': '3e6c32335a522efd17b45d5168754ce72bc2849db5b8ec4de84089b5514e980f',
    'branched_tube_y': 'a78968720d500b3e3dcb72b93918c13a4203462a49abdb85ec1c85b25a38e3d5',
    'curved_tube_120': '3b957c06c238c2c458dbfba42c13fda68d72846aa4522b7af01f1477ddeef75a',
}


@pytest.mark.parametrize(
    'name,totals',
    [
        ('four_arm_crossing', (15, 74, 18, 14, 22)),
        ('paired_channel_junctions', (28, 140, 16, 12, 20)),
        ('branched_tube_y', (8, 64, 1, 1, 1)),
        ('curved_tube_120', (36, 252, 2, 0, 3)),
    ],
)
def test_physical_exit_inventory(name, totals):
    root = study.ROOT / 'devguide/evidence'
    saved = study._read(root / f'dfnd_route_escape_v1/{name}.json.gz', DIGESTS[name])
    model, tips, trials = study.inputs(name)
    assert saved['model_sha256'] == model.digest
    assert saved['protocol_sha256'] == study.sha256(study.PLAN.read_bytes()).hexdigest()
    assert set(saved['scientific_attribution']) == {'python', 'rust'}
    assert tips.keys() == saved['openings'].keys()
    ids = set(saved['openings'].values())
    assert (
        ids
        == set(saved['physical'].values())
        == {o['id'] for o in saved['public']['openings']}
    )
    rows = saved['rows']
    assert (
        len(rows),
        *(
            sum(len(r[k]) for r in rows)
            for k in ('rays', 'frame', 'projected', 'reachable')
        ),
    ) == totals
    for t, r in zip(trials, rows, strict=True):
        assert t['p'] == study._decode(r['position_nm'])
        assert t['n'] == tuple(r['normal'])
        assert r['terminals'] == [saved['openings'][k] for k in t['pair']]
        assert set(r['projected']) <= set(r['frame']) <= set(r['reachable']) <= ids
        assert set(r['frame']) - set(r['terminals']) == set(r['side'])
        assert set(r['frame']) & set(r['terminals']) == set(r['terminal'])
        station = rays.Station(model, t['p'])
        assert {tuple(v['direction']) for v in r['rays'] if v['frame']} == set(
            rays.frame(t['n'])
        )
        for ray in r['rays']:
            d = tuple(ray['direction'])
            assert sum(x * y for x, y in zip(t['n'], d, strict=True)) == 0
            q = station.shoot(d)
            if q is None:
                assert ray['exit_nm'] is None and 'opening' not in ray
            else:
                assert (
                    q == study._decode(ray['exit_nm'])
                    and ray['opening'] in r['reachable']
                )
        if name == study.BEND:
            assert t['saved'] == r['reachable']
            assert not r['side']
        if name in study.DIGESTS:
            assert (r['frame'] != r['reachable']) == (
                abs(t.get('offset', 0)) == 32 and t['p'][2] == 0
            )
    if name == study.Y:
        assert rows[3]['side'] == [saved['openings']['north']]
        assert not rows[-1]['reachable']
    if name == 'four_arm_crossing':
        names = saved['openings']
        assert set(rows[6]['side']) == {names['north'], names['south']}
        assert set(rows[-1]['side']) == {names['east'], names['west']}


def test_bend_has_a_direct_terminal_exit_between_sampled_rays():
    model, _, _ = study.inputs(study.BEND)
    main = study._read(
        study.ROOT / 'devguide/evidence/dfnd_bend_sections_v1.json.gz', study.MAIN
    )
    cut = main['cuts'][-1]
    assert (cut['fraction'], cut['half_span']) == ('255/256', '1/8')
    (witness,) = [w for w in cut['boundary'] if w['piece'] == cut['selected']]
    assert witness['opening'] == 3
    assert segment_is_free(
        model, study._decode(cut['position_nm']), study._decode(witness['point_nm'])
    )
