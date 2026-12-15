"""Probe capacity, projected turns and path choices on finite test networks."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import corridor_path as route
from devtools.benchlab import helical_paths as paths
from devtools.reference_validator.model import Box, Model, point


def test_half_open_ray_and_axis_contact():
    ring = list(map(point, [(1, 0, 2), (0, 1, 2), (-1, 0, 2), (0, -1, 2), (1, 0, 3)]))
    assert paths.projection(ring)['crossings'] == 1
    assert paths.projection(ring[::-1])['turns'] == -1
    assert paths.projection(ring[:3])['turns'] == 0.5
    assert paths.projection([ring[3], ring[0], ring[3]])['crossings'] == 0
    assert F(paths.projection(ring)['axis_distance2_nm2']) == F(1, 2)
    for p in ([ring[0], ring[2]], [ring[0], point([0, 0, 1])]):
        record = paths.projection(p)
        assert record['turns'] is None and record['crossings'] is None


def test_uniform_segments_agree_with_reference_and_preserve_interior_ties():
    box = Box(point((-2, -2, -2)), point((2, 2, 2)))
    xyz = [(0, 0, 1), (0, 0, -1)]
    model = Model.from_spheres(xyz, [F(1, 4)] * 2, F(3, 4), domain=box)
    sites = paths.Sites(model)
    for y in (0, F(1, 2**80), 1):
        path = [point((-1, y, 0)), point((F(4, 3), y, 0))]
        row = sites.measure(path)
        ref = route.measure(model, path)
        for field in (
            'points_nm',
            'capacity_nm',
            'clear',
            'segments_clear',
            'length_nm',
            'tortuosity',
            'atoms',
            'limits',
        ):
            assert row[field] == ref[field]
        assert row['clear'] == bool(y)
        assert row['atoms'] == [0, 1]
    with pytest.raises(ValueError):
        sites.measure([path[0], point((5, 0, 0))])
    with pytest.raises(ValueError):
        paths.Sites(Model.from_spheres(xyz, [1, 2], 0, domain=box))


def test_length_and_capacity_and_projection_are_different_objectives():
    p = list(map(point, [(1, -1, 0), (1, 1, 1), (-3, -1, 0), (-3, 1, 1)]))
    graph = paths.Network()
    for i, j, d in [(0, 1, 2), (0, 2, 4), (2, 3, 5), (3, 1, 4)]:
        graph.link(i, j, p[i], p[j], F(d))
    assert graph.paths(0, 1)['length'] == [0, 1]
    assert graph.paths(0, 1)['widest'] == [0, 2, 3, 1]
    assert graph.paths(0, 1)['ray_0'] == [0, 2, 3, 1]
    assert graph.paths(0, 1)['ray_1'] == [0, 1]
    assert graph.paths(1, 0)['ray_-1'] == [1, 0]
    assert graph.paths(0, 8) == {}
    assert all(len(v) == len(set(v)) for v in graph.paths(0, 1).values())


def test_shortcut_can_remove_detour_but_must_keep_turn_and_capacity():
    box = Box(point((-4, -4, -4)), point((4, 4, 4)))
    model = Model.from_spheres([(0, 0, 0)], [F(1, 2)], F(1, 4), domain=box)
    sites = paths.Sites(model)
    p = list(map(point, [(1, -1, 0), (0, -2, 0), (-3, -1, 0), (-3, 1, 0), (1, 1, 0)]))
    q = paths.shorten(sites, p)
    assert len(q) < len(p) and len(q) > 2
    assert paths.projection(q)['crossings'] == 0
    assert paths.shorten(sites, [p[0], p[2], p[3], p[4]], F(9, 10)) == [
        p[0],
        p[2],
        p[3],
        p[4],
    ]
