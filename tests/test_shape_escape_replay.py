"""Audit public shape and access readings against separately certified controls."""

from fractions import Fraction as F

import numpy as np
import pytest

from devtools.benchlab import shape_escape_reference as ref
from devtools.benchlab import shape_escape_replay as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.well_collar import build_network
from topomt.dfnd import available_dfnd_backends


def test_plot_shows_the_four_limits_and_all_seven_off_course_centers():
    from devtools.benchlab.plot_shape_escape import draw

    profile, section = draw().axes
    fit, gate = profile.lines[:2]
    x, limits = np.asarray(fit.get_xydata()).T
    assert list(x[limits == max(limits)]) == [1.5625, 4.6875, 7.8125, 10.9375]
    assert max(limits) == pytest.approx(4.60027054)
    assert np.asarray(gate.get_xydata())[0, 1] == pytest.approx(4.56235254)
    assert max(limits) < 4.625
    observed = np.asarray(section.collections[0].get_offsets())
    assert sorted(observed[:, 1]) == [10.9375] * 3 + [14.0625] * 4
    assert np.asarray(section.lines[0].get_xydata())[0, 1] == pytest.approx(14.925)


def test_loss_of_the_line_cannot_validate_an_empty_capture():
    source = ref.controls.fixture('stepped_floor')[0]
    points = ref.void_centers(source, F(0.4625))
    with pytest.raises(ArithmeticError, match='bijection'):
        study.check_inventory(points, ['same'] * len(points), {'same'})
    with pytest.raises(ArithmeticError, match='bijection'):
        study.check_inventory(points, [], set())
    keys = [str(i) for i in range(len(points))]
    with pytest.raises(ArithmeticError, match='bijection'):
        study.check_inventory(points, keys, {*keys, 'extra'})


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_four_off_axis_neighbors_share_only_their_own_void(backend):
    case = 'stepped_floor'
    source = ref.controls.fixture(case)[0]
    row = study.capture(
        source, build_network(source), study.references()[case], ref.TEST, backend
    )
    assert row['families'] == {'void': 7}
    assert len(row['voids']) == 7
    entries = row['points']
    mids = {entries[f'mid-{i}']['feature_id'] for i in range(1, 5)}
    assert len(mids) == 4
    assert mids < set(row['voids'])
    for i in range(1, 5):
        name = f'mid-{i}'
        for sign in '+-':
            assert (
                entries[f'{name}/{sign}5']['feature_id'] == entries[name]['feature_id']
            )
            assert entries[f'{name}/{sign}15']['access'] == 'excluded'


@pytest.mark.parametrize('name, count', [('stepped_floor', 7), ('transition', 8)])
def test_a_local_shape_and_an_anchored_enclosure_have_independent_scope(name, count):
    record = _read(ref.ROOT / f'shape_escape_{name}_v1.json.gz', study.REPLAYS[name])
    assert record['matched_backends'] == ['python', 'rust']
    assert (record['reference_sha256'], record['followup_sha256']) == (
        study.REFERENCE,
        study.FOLLOWUP,
    )
    original = _read(ref.ROOT / 'shape_escape_reference_v1.json.gz', study.REFERENCE)[
        'cases'
    ][name]
    assert record['model_sha256'] == original['model_sha256']
    assert record['cuts'][0]['graph']['result_key'] == original['result_key']
    for row, probe in zip(record['cuts'], study.RADII, strict=True):
        assert F(row['probe_nm']) == probe
        for key, point in row['points'].items():
            assert point['access'] == ref.access(original['anchors'][key], probe)
            if probe == ref.BASE:
                assert point['feature_type'] == 'pocket' and point['mouths'] == [
                    'MOU-1'
                ]
                assert (
                    point['vertical']['limiting_atoms']
                    and point['escape']['limiting_atoms']
                )
        if probe in (ref.TEST, F(0.4625)):
            assert row['families'] == {'void': count}
            expected = ref.void_centers(ref.controls.fixture(name)[0], probe)
            assert {
                tuple(map(F, v['center_nm'])) for v in row['voids'].values()
            } == set(expected)
            assert len({v['component_key'] for v in row['voids'].values()}) == count
    base, tilted, lateral, _, enclosed, later, dry = record['cuts']
    for key, cut in [
        ('column', lateral),
        *([('gap', lateral), ('shallow', tilted)] if name == 'stepped_floor' else []),
    ]:
        reading = base['points'][key]
        assert (
            F(reading['vertical']['capacity_nm'][1])
            < F(cut['probe_nm'])
            < F(reading['escape']['capacity_nm'][0])
        )
        assert cut['points'][key]['access'] == 'open'
    assert enclosed['points']['mid-3']['access'] == 'enclosed'
    assert all(p['access'] == 'excluded' for p in later['points'].values())
    assert dry['families'] == {} and dry['dry_cells'] > later['dry_cells']
