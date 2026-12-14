"""Keep opening selection independent of the supplied path."""

from fractions import Fraction as F

from devtools.benchlab import automatic_corridor as experiment
from devtools.benchlab import centering_study as study


def test_straight_opening_bound_can_exceed_the_path_limit():
    rows = experiment.straight(study.sources()['straight'])
    assert len(rows) == 2
    for meshes in rows.values():
        assert set(meshes) == {'16', '20'}
        for row in meshes.values():
            metrics = row['metrics']
            assert metrics['clear'] and metrics['atoms'] == [4, 5, 6, 7]
            for mouth in row['mouths']:
                assert mouth['attained']
                assert F(mouth['upper']['limit_nm'][0]) > F(metrics['capacity_nm'][1])
                (p,) = mouth['candidates']
                assert len(p['patch_ids']) == 2


def test_refuse_attachment_that_cuts_a_wall_even_if_the_path_fits():
    best = dict(clear=True, capacity_nm=['1', '1'])
    wider = dict(clear=True, capacity_nm=['2', '2'])
    assert experiment.accept(dict(triangles=[True, True], metrics=wider), best)
    for flags in ([False, True], [True, False], []):
        assert not experiment.accept(dict(triangles=flags, metrics=wider), best)
    assert not experiment.accept(dict(triangles=[True, True], metrics=best), best)
    assert not experiment.accept(
        dict(triangles=[True, True], metrics=dict(wider, clear=False)), best
    )


def test_complete_curve_is_checked_below_the_weaker_opening():
    saved = study._read(
        study.tube.CASE / 'opening_points_v1.json.gz',
        '415a5870053284c07b0547820ac1c98332562283d6506d03929a5b9f9122d40b',
    )
    assert saved['protocol_sha256'] == experiment.PROTOCOL
    assert saved['length_unit'] == 'nm' and saved['parent_sha256'] == study.PARENT
    assert saved['straight'] == experiment.straight(study.sources()['straight'])
    assert saved['closed']['mouths'] == []
    bend = saved['bend']
    assert bend['selected'] == '0-1-refined'
    assert set(bend['trials']) == {'0-0', '0-1', '1-0', '1-1'}
    assert bend['passage']['openings'] == [2, 3] and bend['passage']['component'] == 1
    assert len(bend['passage']['segments']) == 16
    assert all(m['attained'] for m in bend['mouths'])
    assert bend['bound']['upper'] == bend['mouths'][0]['upper']
    assert F(bend['metrics']['capacity_nm'][1]) < F(
        bend['bound']['upper']['limit_nm'][0]
    )
    model = study.bend_model()
    study._identity(model, bend['metrics'])
    (hit,) = bend['metrics']['limits']
    assert hit['atoms'] == [79] and 0 < F(hit['t']) < 1
    for key, trial in bend['trials'].items():
        i, j = map(int, key.split('-'))
        ends = [
            m['candidates'][k]['xyz_nm']
            for m, k in zip(bend['mouths'], (i, j), strict=True)
        ]
        assert trial['metrics']['points_nm'][::8] == ends
        assert (
            trial['metrics']['points_nm'][1:-1] == bend['original']['points_nm'][1:-1]
        )
        assert experiment.accept(trial, bend['original'])
        refined = trial['refinement']
        assert study.improves(refined, trial['metrics'])
        assert refined['metrics']['points_nm'][::16] == ends
        assert not study.improves(refined, bend['metrics'])
    assert bend['trials']['0-1']['refinement']['metrics'] == bend['metrics']
