"""Verify interior bypass and hidden exit through public DFND readings."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import fold_roof_reference as ref
from devtools.benchlab import fold_roof_replay as replay
from devtools.benchlab.well_collar import build_network
from topomt.dfnd import available_dfnd_backends


def test_figure_shows_two_clear_spans_and_a_barrier_above_the_detour():
    import numpy as np

    from devtools.benchlab.plot_fold_roof import draw

    profile, roof = draw().axes
    radius = np.asarray(profile.lines[0].get_ydata(), dtype=float)
    assert len(np.flatnonzero(np.diff(radius > 1.58))) == 4
    assert max(radius) == pytest.approx(1.592818234)
    barrier, route = [
        np.asarray(line.get_xydata(), dtype=float) for line in roof.lines[:2]
    ]
    assert list(barrier[:, 0]) == [-5.0, -5.0]
    assert min(barrier[:, 1]) == pytest.approx(3.41328125)
    assert min(barrier[:, 1]) > route[3, 1]
    assert tuple(route[-1]) == pytest.approx((4.0, 6.0))


@pytest.fixture(scope='module')
def examples():
    return ref.models(), replay.reference_cases()


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_split_line_does_not_split_the_owner(examples, backend):
    models, expected = examples
    name = 'folded_corner'
    model = models[name]
    row = replay.read_cut(
        model, build_network(model), expected[name], F(0.158), backend
    )
    points = row['readings']
    assert points['dip']['access'] == 'excluded'
    assert points['left']['access'] == points['right']['access'] == 'open'
    assert points['left']['component_key'] == points['right']['component_key']
    assert points['left']['mouths'] == points['right']['mouths']
    assert row['paths']['chord']['status'] == 'blocked_route'
    assert row['paths']['bypass']['status'] == 'measured'


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_cover_changes_the_route_at_the_same_station(examples, backend):
    models, expected = examples
    for name, direct in [('covered_groove', False), ('open_groove', True)]:
        model = models[name]
        row = replay.read_cut(
            model, build_network(model), expected[name], model.probe, backend
        )
        position = row['readings']['station']
        assert position['access'] == 'open'
        assert position['mouths'] == [expected[name]['mouth']]
        assert position['exit']['limiting_atoms'] == ([74] if direct else [245])
        if not direct:
            assert row['paths']['vertical']['status'] == 'blocked_route'


def test_result_identity_is_required_even_with_the_same_display_names(examples):
    models, expected = examples
    model = models['covered_groove']
    with pytest.raises(ValueError, match='model'):
        replay.read_cut(model, None, expected['open_groove'], model.probe, 'python')
