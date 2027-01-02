import gzip
import json
from fractions import Fraction
from itertools import pairwise, product

from devtools.benchlab.molecular_exit_comparison import RECEIPT
from devtools.benchlab.probe_roadmap import ProbeRoadmap, crosses_triangle
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free


def test_triangle_filter_requires_the_segment_to_hit_the_finite_chart():
    triangle = (point([0, 0, 0]), point([2, 0, 0]), point([0, 2, 0]))
    half = Fraction(1, 2)
    assert crosses_triangle(point([half, half, -1]), point([half, half, 1]), triangle)
    assert not crosses_triangle(point([2, 2, -1]), point([2, 2, 1]), triangle)
    assert crosses_triangle(point([1, 0, 0]), point([1, 0, 1]), triangle)
    assert crosses_triangle(point([half, half, 0]), point([1, half, 0]), triangle)


def test_cartesian_path_detours_inside_the_hull_around_a_blocked_chord():
    model = Model.from_spheres(
        [*product((-2, 2), repeat=3), (0, 0, 0)],
        [Fraction(1, 10)] * 8 + [Fraction(3, 5)],
        Fraction(1, 10),
        domain=Box(point([-2, -2, -2]), point([2, 2, 2])),
    )
    a, b = point([-1, 0, 0]), point([1, 0, 0])
    assert not segment_is_free(model, a, b)
    path = ProbeRoadmap(model, Fraction(1, 4)).path(a, b)
    assert path is not None
    assert (path[0], path[-1]) == (a, b)
    assert len(path) > 2
    assert all(segment_is_free(model, u, v) for u, v in pairwise(path))


def test_the_seven_reported_2pk4_mouths_have_verified_routes_to_one_hull_point():
    row = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    mouths = row['mouths']
    assert len(mouths) == 7
    triangles = [t for m in mouths for t in m['triangles']]
    assert len(triangles) == 28
    assert {t['location'] for t in triangles} == {'interior'}
    assert sum(len(t['samples']) for t in triangles) == 24
    exterior = row['common_hull_ray']['points_nm'][-1]
    for mouth in mouths:
        route = mouth['common_exit_route']
        assert route['points_nm'][0] == mouth['selected']['position_nm']
        assert route['points_nm'][-1] == exterior
        assert route['clearance']['limit_A'][0] > 1.4
    assert row['direct_anchor_to_exit']['fit'] == 'overlap'
    assert row['common_anchor_route']['clearance']['fit'] == 'free'
    assert len(row['alternative_openings']) == 12
    assert all(a['status'] == 'unresolved' for a in row['alternative_openings'])


def test_2pk4_hull_certificate_connects_all_eighty_witnesses_of_the_common_opening():
    row = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    surface = row['hull_surface']
    (component,) = surface['common_opening_connected_sets']
    assert len(component) == row['common_opening_patch_count'] == 80
    opening_id = row['common_opening_id']
    assert (
        sum(
            link['opening_ids'] == [opening_id, opening_id]
            for link in surface['certified_links']
        )
        == 87
    )
    assert surface['links_between_recorded_openings'] == []
