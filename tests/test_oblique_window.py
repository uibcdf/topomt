"""Check oblique access against a vacancy construction, independent cuts and dry flux."""

from fractions import Fraction as F
from itertools import pairwise

import pytest

from devtools.benchlab import oblique_window as study
from devtools.benchlab import section_opening_study as earlier
from devtools.benchlab import window_directions as views
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.route_escape import Station
from devtools.benchlab.slab_exits import SlabExits
from devtools.benchlab.slab_reference import verify
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import segment_is_free


@pytest.fixture(scope='module')
def saved():
    raw = _read(
        study.FOLDER / 'results.json.gz',
        'fcf729f687bb758005929b57712b01f5c1563bbf0ce8b7d32e16966a57be4a36',
    )
    assert (
        raw['source_sha256'] == study.SOURCE
        and raw['protocol_sha256'] == study.PROTOCOL
    )
    return raw['profiles']


def test_seed_and_strict_tangencies():
    models, cfg = study.inputs()
    assert [m.probe for m in models] == [F(3, 32), F(7, 64), F(15, 128)]
    for m, level in zip(models, ['3/8', '7/16', '15/32'], strict=True):
        assert len(m.atoms) == 92
        p = study.diagonal(F(level))
        assert Station(m, p).shoot((-3, 4, 0)) is None
        path = study.witness(F(level))
        assert p == path[0] and path[-1][1] == F(1, 2)
        assert all(segment_is_free(m, a, b) for a, b in pairwise(path))
        d = study.edge(m)
        assert 1 - study.rho(m) < d.lower < d.upper < F('0.136')
        assert d.upper - d.lower < F(1, 10**18)
    assert cfg['slab_half_width_nm'] == '1/20'


def test_limiting_segment_includes_both_ends_and_retains_tangency():
    # A closest approach beyond a finite segment must be clipped at its end.
    assert views.minimum_squared([(1, 2, 0)], (2, 0, 0), 1, 1) == 4
    assert views.minimum_squared([(3, 1, 0)], (2, 0, 0), 1, 1) == 2
    assert views.minimum_squared([(-1, 1, 0)], (2, 0, 0), 1, 1) == 2
    assert views.minimum_squared([(1, 1, 0)], (1, 2, 0), 1, 1) == F(1, 5)
    with pytest.raises(ValueError):
        views.minimum_squared([(1, 2, 0)], (0, 0, 0), 1, 1)


def test_outward_area_vector_is_independent_of_order():
    corners = [point([0, 0, 0]), point([1, 0, 0]), point([0, 1, 0])]
    assert views.outward(corners, point([0, 0, 1])) == (0, 0, -F(1, 2))
    assert views.outward(corners[::-1], point([0, 0, 1])) == (0, 0, -F(1, 2))
    with pytest.raises(ValueError):
        views.outward(corners, point([0, 0, 0]))


def test_shore_pattern_preserves_direction_and_ignores_subdivision():
    normal = (F(1), F(2), F(0))
    opposite = tuple(-x for x in normal)
    half = tuple(x / 2 for x in normal)
    split = views.surface([half, half])
    assert split['area_vector_nm2'] == ['1', '2', '0']
    assert views.surface([opposite])['area_vector_nm2'] == ['-1', '-2', '0']
    for k in ('moments', 'area_nm2'):
        assert split[k] == pytest.approx(views.surface([normal])[k])
        assert split[k] == pytest.approx(views.surface([opposite])[k])


@pytest.mark.parametrize('index', [0, 1, 2])
def test_transverse_access_by_scale(index, saved):
    models, cfg = study.inputs()
    model = models[index]
    rows = study.passages(model, cfg)
    old = saved[index]
    for field in (
        'model_sha256',
        'topology_sha256',
        'counts',
        'physical',
        'public',
    ):
        assert rows[field] == old[field]
    assert rows['dry']['cells'] == old['dry']['cells']
    for bank, expected in zip(rows['dry']['banks'], old['dry']['banks'], strict=True):
        assert bank['support'] == expected['support']
        assert bank['volume_nm3'] == expected['volume_nm3']
        for kind in ('hull', 'shore'):
            surface = bank[kind]
            assert surface['area_vector_nm2'] == expected[kind]['area_vector_nm2']
            for field in ('area_nm2', 'moments'):
                assert surface[field] == pytest.approx(expected[kind][field])
    assert {'geometry', 'dfnd'} <= {
        r['context']['method'] for r in old['scientific_attribution']['references']
    }
    assert rows['counts']['reference_regions'] == 1
    assert rows['counts']['reference_openings'] == 3
    assert set(rows['physical']) == {'west', 'east', 'north'}
    assert rows['public']['scope'] == 'topological_family'
    radius = study.rho(model)
    selected = rows['cuts']
    for label, result in selected.items():
        assert result == {
            k: v for k, v in old['cuts'][label].items() if not k.startswith('grid_')
        }
    assert len(selected) == 14
    for name in ('west', 'east'):
        assert selected[name]['plane'] == []
        assert selected[name]['slab'] == [name]
    for level in cfg['levels']:
        row = selected[level]
        for field, extra in [('plane', F()), ('slab', F(1, 4))]:
            t = max(F(1, 2) - F(level) - extra, F())
            north = t < F(1, 2) and t**2 + (1 - t) ** 2 > radius**2
            assert row[field] == (['north'] if north else [])
        assert row['plane'] == row['intersects']
        assert set(row['paths']) <= set(row['plane'])
    assert rows['dry']['cells'] and rows['dry']['banks']
    assert any(bank['shore']['area_nm2'] > 0 for bank in rows['dry']['banks'])


def test_mirrored_dry_banks_and_different_local_access(saved):
    a, b, c = saved
    assert a['dry'] == b['dry'] == c['dry']
    assert a['dry']['cells'] == 164
    large, left, right = sorted(a['dry']['banks'], key=lambda row: -len(row['ids']))
    assert large['shore']['area_vector_nm2'] == ['0', '3/4', '0']
    for bank in (left, right):
        assert all(
            F(a) + F(b) == 0
            for a, b in zip(
                bank['shore']['area_vector_nm2'],
                bank['hull']['area_vector_nm2'],
                strict=True,
            )
        )
    assert left['shore']['moments'] == pytest.approx(right['shore']['moments'])
    assert left['shore']['area_nm2'] == pytest.approx(right['shore']['area_nm2'])
    assert {v['shore']['area_vector_nm2'][0] for v in (left, right)} == {
        '3/16',
        '-3/16',
    }
    assert a['cuts']['3/8']['plane'] and not b['cuts']['3/8']['plane']
    first, second = b['cuts']['3/8'], b['cuts']['7/16']
    assert first['grid_32'] == second['grid_32']
    assert not first['plane'] and second['plane'] == ['north']


def test_direct_slab_targets_after_the_grid_experiment(saved):
    models, cfg = study.inputs()
    for model, old in zip(models, saved, strict=True):
        data = native_data(model, backend='python')
        names = {v['id']: k for k, v in old['physical'].items()}
        simple = study.slab_trials(model, data, cfg, patches_only=True)
        assert sum(bool(simple[k]) for k in cfg['levels']) == 8
        assert all(simple[k] for k in ('west', 'east'))
        results = study.slab_trials(model, data, cfg, patches_only=False)
        for name, trial in results.items():
            row = old['cuts'][name]
            assert simple[name].keys() <= trial.keys()
            assert {names[i] for i in trial} == set(row['slab'])
            for hits in (simple[name], trial):
                for i, q in hits.items():
                    assert earlier._locate(data, q) == i
                    assert segment_is_free(
                        model, study.prior._decode(row['point_nm']), q
                    )
    assert (
        sum(
            bool(v['grid_32']['in_slab'])
            for r in saved
            for v in r['cuts'].values()
            if 'grid_32' in v
        )
        == 13
    )


def test_one_slab_can_contain_two_openings_in_separate_pieces():
    model, tips, _ = earlier.offset_fork()
    data = native_data(model, backend='python')
    p, n, w = point([F(1, 4), 0, 0]), (1, 0, 0), F(1, 20)
    ids = {k: earlier._locate(data, q) for k, q in tips.items()}
    screen = study.Sections(model, data.dfn.region_graph, set(ids.values()))
    with pytest.raises(ValueError, match='offset'):
        screen.slab_targets(p, n, -w)
    assert screen.slab_targets(p, n, w).keys() == {ids['north'], ids['south']}
    assert screen.slab_targets(p, n, 0).keys() == screen.points(p, n).keys()
    assert screen.slab_targets(p, (4, 0, 0), 4 * w) == screen.slab_targets(p, n, w)
    solver = study.prior.CellSections(model, study.prior.topology_certificate(model))
    checked = dict(study.prior._checked(solver, tips.values()))
    mapping = {ids[k]: checked[q] for k, q in tips.items()}
    row = SlabExits(model, lambda q: earlier._locate(data, q)).cut({'p': p}, n, w)
    verify(solver, {'p': p}, n, w, row, mapping)
    assert row['reachable']['p'] == [ids['south']]
    assert {i for piece in row['parts'] for i in piece['openings']} == {
        ids['north'],
        ids['south'],
    }


def test_same_rays_are_nested_with_increasing_probe():
    models, _ = study.inputs()
    samples = views.sky(models, study.diagonal(F(1, 2)), 16, F(1, 20))
    assert 0 < samples[2]['exits'] <= samples[1]['exits'] <= samples[0]['exits']
    assert all(s['total'] == 512 and s['blocked'] and s['visible'] for s in samples)
    assert all(0 <= s['in_slab'] < s['exits'] for s in samples)
    with pytest.raises(ValueError):
        views.sky(models, point([-1, 0, 0]), 16, F(1, 20))
