"""Challenge the orientation of a transverse cut in the side-window U."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import u_section_reference as base
from devtools.benchlab import u_tilt_reference as ref
from devtools.benchlab import u_tilt_study as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.reference_validator.model import Box, point, record_digest


@pytest.fixture(scope='module')
def model():
    return base.model('window')


def test_bounded_band_needs_both_lip_and_central_row(model):
    band = ref.band(model)
    assert set(band) == {'lip', 'central'}
    lo, hi = [tuple(map(F, x['slope'])) for x in band.values()]
    assert 0 < lo[0] < lo[1] < F(1, 16) < hi[0] < hi[1] < F(1, 4)
    for row in band.values():
        a, b = map(F, row['half_span_nm'])
        assert F('0.04') < a < b < F('0.12')
        assert b - a < F('1e-11')
    # One of the defining pairs is absent.
    changed = replace(
        model,
        atoms=tuple(a for a in model.atoms if a.center != (0, F(0.15), F(0.9))),
        domain=Box(point([-1, -1, 0]), point([1, 1, 2])),
    ).with_center_hull()
    with pytest.raises(ValueError, match='Incomplete barrier'):
        ref.band(changed)


def test_independent_cuts_cover_an_obstructed_window_and_terminal_access(model):
    path = base.path(model)
    rows = ref.trials(model, path)
    controls = base.targets('window', model)
    assert len(rows) == 44
    assert record_digest(rows) == ref.PREDICTIONS
    for arm in ('left', 'right'):
        for z in ('5.5', '6', '7.5', '9.5'):
            horizontal = rows[f'{arm}/{z}/horizontal']
            target = controls['z' + z]
            assert horizontal['reachable'] == target['reachable'][arm]
            assert horizontal['present'] == target['present']
            for span in ('16', '8'):
                assert (
                    rows[f'{arm}/{z}/L{span}']['position_nm']
                    == horizontal['position_nm']
                )
        assert rows[f'{arm}/11.9/L3']['reachable'] == [arm]
        other = 'right' if arm == 'left' else 'left'
        assert other in rows[f'{arm}/5.1/L8']['present']
        assert other not in rows[f'{arm}/5.1/L8']['reachable']
    assert rows['left/5.5/low']['reachable'] == ['side']
    assert rows['left/5.5/high']['reachable'] == []
    for key, expected in [('lip', [[], ['side']]), ('central', [['side'], []])]:
        assert [
            rows['left/5.5/' + key + suffix]['reachable'] for suffix in ('-', '+')
        ] == expected


def test_reference_refuses_an_unproved_barrier(model, monkeypatch):
    monkeypatch.setattr(base, '_covered', lambda *args: False)
    with pytest.raises(ValueError, match='barrier'):
        ref.predict(model, (-base.X, F(0), F('0.55')), (0, 0, 1))


def test_station_views_of_one_plane_have_distinct_access(model):
    rows = ref.trials(model, base.path(model))
    targets = study.planes(rows)
    assert set(targets) == set(rows)
    assert all(set(p) == {'stations', 'normal'} for p in targets.values())
    assert study.plane_key(targets['left/7.5/L16']) == study.plane_key(
        targets['right/7.5/horizontal']
    )
    assert study.plane_key(targets['left/6/L16']) != study.plane_key(
        targets['right/6/L16']
    )
    assert study.plane_key(targets['right/11.9/L3']) != study.plane_key(
        targets['right/11.9/horizontal']
    )
    labels = {'left': 1, 'right': 2, 'side': 3}
    cut = dict(present=[3], reachable=dict(route=[]))
    study.check_access(rows['left/7.5/L16'], cut, labels)
    with pytest.raises(ValueError, match='reach'):
        study.check_access(rows['right/7.5/L16'], cut, labels)
    with pytest.raises(ValueError, match='opening'):
        study.check_access(rows['left/7.5/L16'], cut, dict(labels, side=2))


def test_both_backends_and_independent_sections_match_the_frozen_predictions(model):
    evidence = base.ROOT / 'devguide/evidence'
    data = _read(
        evidence / 'dfnd_u_tilt_v1.json.gz',
        'b6761f1552c3bb02f91be01af71f38e1a646305c393985fd709f32fe5897ec7f',
    )
    original = _read(evidence / 'dfnd_u_sections_v1.json.gz', ref.PARENT)['cases'][
        'window'
    ]
    assert data['schema'] == 'topomt.benchlab.u-tilt/1'
    assert data['protocol_sha256'] == ref.PROTOCOL
    assert data['parent_sha256'] == ref.PARENT
    assert data['model_sha256'] == model.digest
    assert data['topology_sha256'] == original['physical']['topology_sha256']
    assert data['labels'] == original['labels']
    assert data['owner'] == {
        k: v for k, v in original['observed'].items() if k != 'cuts'
    }
    assert set(data['scientific_attribution']) == {'python', 'rust'}
    assert data['band'] == ref.band(model)
    expected = data['predictions']
    assert record_digest(expected) == data['predictions_sha256'] == ref.PREDICTIONS
    targets = study.planes(expected)
    cuts = data['cuts']
    assert set(cuts) == set(targets) and len(cuts) == 44
    assert len({tuple(c['plane']) for c in cuts.values()}) == data['plane_count'] == 28
    for key, cut in cuts.items():
        assert tuple(map(F, cut['plane'])) == study.plane_key(targets[key])
        assert cut['present'] == sorted(
            data['labels'][k] for k in expected[key]['present']
        )
        assert cut['reachable'] == sorted(
            data['labels'][k] for k in expected[key]['reachable']
        )
        assert set(cut['present']) == {w['opening'] for w in cut['boundary']}
        assert cut['reachable'] == cut['parts'][cut['selected']]['openings']
        assert sorted(p['reference_piece'] for p in cut['parts']) == list(
            range(len(cut['parts']))
        )
        assert not any(hit['coplanar_next'] for hit in cut['hits'])
    assert Counter(len(c['hits']) for c in cuts.values()) == {1: 2, 2: 42}
    for arm in ('left', 'right'):
        assert cuts[arm + '/6/horizontal']['reachable'] == [data['labels']['side']]
        for h in ('L16', 'L8'):
            assert not cuts[arm + '/6/' + h]['reachable']
    # Both route crossings can lie in one piece, with the window in another.
    lip = cuts['left/5.5/lip-']
    assert lip['present'] == [data['labels']['side']] and not lip['reachable']
    assert len({h['patch'] for h in lip['hits']}) == 1 and len(lip['parts']) == 2
