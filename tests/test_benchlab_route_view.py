"""Replay checked paths through the TopoMT addon's real shape boundary."""

import numpy as np
import pytest

from devtools.benchlab import route_view
from topomt import pyunitwizard as puw


@pytest.mark.parametrize(
    ('case', 'sizes'),
    [('y', [2, 2, 2]), ('bend', [17]), ('automatic', [17]), ('widest', [45])],
)
def test_route_geometry_keeps_stations_and_never_joins_unrelated_ends(case, sizes):
    model, routes = route_view.paths(case)
    assert [len(p) for p in routes.values()] == sizes
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        view = route_view.scene(case)
    try:
        messages = [
            m['options'] for m in view._shape_history if m['op'] == 'add_channel_tube'
        ]
        assert len(messages) == len(routes)
        for (name, path), options in zip(routes.items(), messages, strict=True):
            assert (
                options['tube_style'] == 'segments'
                and not options['smoothing_subdivisions']
            )
            np.testing.assert_allclose(
                options['centers'], np.asarray(path, dtype=float) * 10
            )
            assert all(0 < r < 10 * float(model.probe) for r in options['radii'])
            assert options['tag'].endswith(name)
        if case == 'y':
            assert len({tuple(m['centers'][0]) for m in messages}) == 1
            assert len({tuple(m['centers'][-1]) for m in messages}) == 3
        else:
            (caps,) = [
                m['options']['alpha_spheres']
                for m in view._shape_history
                if m['options'].get('tag') == 'benchlab-bend-joints'
            ]
            np.testing.assert_allclose(caps['centers'], messages[0]['centers'])
            np.testing.assert_allclose(caps['radii'], messages[0]['radii'])
    finally:
        view.close()


def test_unknown_case_is_rejected():
    with pytest.raises(ValueError):
        route_view.paths('other')


def test_two_checked_helical_paths_share_both_ends():
    view = route_view.scene('helix')
    try:
        messages = [
            m['options'] for m in view._shape_history if m['op'] == 'add_channel_tube'
        ]
        assert [len(m['centers']) for m in messages] == [31, 8]
        assert messages[0]['colors'] != messages[1]['colors']
        for i in (0, -1):
            np.testing.assert_allclose(
                messages[0]['centers'][i], messages[1]['centers'][i]
            )
        assert all(
            m['tube_style'] == 'segments' and not m['smoothing_subdivisions']
            for m in messages
        )
    finally:
        view.close()


def test_toroidal_scene_closes_without_interpolating():
    view = route_view.scene('torus')
    try:
        (tube,) = [
            m['options'] for m in view._shape_history if m['op'] == 'add_channel_tube'
        ]
        assert tube['tube_style'] == 'segments' and not tube['smoothing_subdivisions']
        assert len(tube['centers']) == 10
        np.testing.assert_array_equal(tube['centers'][0], tube['centers'][-1])
        assert len({tuple(v) for v in tube['centers']}) == 9
    finally:
        view.close()
