"""Exact shortcuts on DFND boundary supports."""

from fractions import Fraction
from itertools import permutations

import pytest

from topomt.dfnd.core import probe_regions as geometry


def test_face_cover_meets_at_three_balls_and_retains_a_small_free_patch(monkeypatch):
    corners = [(-3, 0, 0), (3, 0, 0), (0, 4, 0)]
    critical = Fraction(25, 8)
    below = geometry.ProbeAtlas(corners, [critical - Fraction(1, 2**75)] * 3, 0)
    face = below.support((0, 1, 2))
    assert len(face.pieces) == 1
    assert face.locate((0, Fraction(7, 8) * below.scale, 0)) == face.pieces[0]
    for radius in (critical, critical + Fraction(1, 2**75)):
        atlas = geometry.ProbeAtlas(corners, [radius] * 3, 0)
        monkeypatch.setattr(
            atlas,
            '_corner_row',
            lambda *_: pytest.fail('covered triangle reached atom search'),
        )
        support = atlas.support((0, 1, 2))
        assert support.pieces == ()
        with pytest.raises(ValueError):
            support.locate((0, 0, 0))


def test_unequal_endpoint_balls_cover_edge_at_exact_contact(monkeypatch):
    corners = [(0, 0, 0), (5, 0, 0)]
    atlas = geometry.ProbeAtlas(corners, [1, 4], 0)
    monkeypatch.setattr(
        atlas, '_corner_row', lambda *_: pytest.fail('covered edge reached atom search')
    )
    assert atlas.support((0, 1)).pieces == ()
    below = geometry.ProbeAtlas(corners, [1, 4 - Fraction(1, 2**70)], 0)
    assert len(below.support((0, 1)).pieces) == 1


def test_one_piece_receives_an_already_free_witness_without_point_location(monkeypatch):
    atlas = geometry.ProbeAtlas([(-3, 0, 0), (3, 0, 0)], [1, 1], 0)
    support = atlas.support((0, 1))
    witness = support.locate((0, 0, 0))
    with pytest.raises(ValueError):
        support.locate(atlas.xyz[0])
    monkeypatch.setattr(
        support, 'locate', lambda *_: pytest.fail('repeated certified location')
    )
    assert support.locate_free((0, 0, 0)) == witness


@pytest.mark.parametrize(
    'triangle,radii',
    [
        ([(0, 0, 0), (6, 0, 0), (0, 3, 0)], [4, 3, 2]),
        ([(0, 0, 0), (7, 0, 0), (2, 1, 0)], [3, 4, 2]),
        ([(0, 0, 0), (7, 0, 0), (2, 0, 0)], [3, 4, 2]),
        ([(0, 0, 0), (6, 0, 0), (0, 3, 0)], [1, 2, 1]),
    ],
)
def test_face_certificate_agrees_with_exact_clipping_for_every_vertex_order(
    triangle, radii
):
    atlas = geometry.ProbeAtlas(triangle, radii, 0)
    for ids in permutations(range(3)):
        corners = tuple(atlas.xyz[i] for i in ids)
        values = {i: tuple(atlas.power(p, i) for p in corners) for i in ids}
        reference = geometry.PowerSupport(atlas, corners, values, False)
        assert atlas.support(ids).pieces == reference.pieces


def test_single_covering_external_ball_skips_clipping_on_overlap_polygon(monkeypatch):
    corners = [(0, 0, 0), (3, 0, 0), (0, 3, 0)]
    atlas = geometry.ProbeAtlas([*corners, (0, 0, 4)], [1, 1, 1, 5], 0)
    monkeypatch.setattr(
        geometry,
        '_free_skeleton',
        lambda *_: pytest.fail('covered polygon reached clipping'),
    )
    assert atlas.polygon(tuple(corners)).pieces == ()


@pytest.mark.parametrize('shift', [0, -(2**77)])
def test_atomic_faces_and_edges_recover_all_exact_owner_vertices(shift):
    xyz = [(0, 0, 0), (8, 1, 0), (0, 7, 2), (2, 3, 1), (3, 0, 0), (2, 3, 1)]
    radii = [1, 1, 1, Fraction(1, 2), Fraction(3, 4), 1]
    atlas = geometry.ProbeAtlas([(x + shift, y, z) for x, y, z in xyz], radii, 0)
    for ids in ((0, 1), (1, 0), (0, 1, 2), (2, 0, 1)):
        actual = atlas.support(ids)
        expected = {}
        for owner in atlas.sites:
            facets = [tuple(atlas.xyz[i] for i in ids)]
            for other in atlas.sites:
                if owner != other:
                    facets = geometry._clip(facets, atlas.bisector(owner, other), False)
                    if not facets:
                        break
            if facets:
                expected[owner] = tuple(sorted(facets[0]))
        assert len(expected) >= 3 and 4 in expected
        assert actual.cells == expected
        for vertex, witness in actual.labels.items():
            assert actual.locate(vertex) == witness


def test_planar_integer_clipping_matches_rational_cells_at_tangencies_and_tiny_offsets():
    from topomt.dfnd.core._homogeneous import planar_skeletons

    q = Fraction
    polygon = (
        (-3, q(1, 7), q(4, 3)),
        (3, q(1, 7), q(4, 3)),
        (3, q(22, 7), q(4, 3)),
        (-3, q(22, 7), q(4, 3)),
    )
    # Rational domain, repeated and reversed cuts, a segment, a singleton and an empty cell.
    groups = [
        [],
        [((1, 2, 0), 3), ((-2, 1, 0), 2)],
        [((3, 0, 0), 9), ((-3, 0, 0), -9)],
        [((1, 0, 0), -3), ((0, 7, 0), 1)],
        [((1, 0, 0), -4)],
    ]
    groups.append([((2**90, 0, 0), 3 * 2**90 - 1), ((0, -7, 0), -1)])
    for planes, (vertices, edges) in zip(
        groups, planar_skeletons(polygon, groups), strict=True
    ):
        polygons = [polygon]
        for plane in planes:
            if polygons:
                polygons = geometry._clip(polygons, plane, False)
        expected_vertices = sorted({p for face in polygons for p in face})
        expected_edges = {
            frozenset((a, b))
            for face in polygons
            for a, b in zip(face[-1:] + face[:-1], face)
            if a != b
        }
        assert list(vertices) == expected_vertices
        assert {frozenset(edge) for edge in edges} == expected_edges


def test_spatial_integer_clipping_matches_rational_faces_through_dimension_changes():
    from itertools import combinations

    from topomt.dfnd.core._homogeneous import spatial_skeletons

    for shift in (0, -(2**81)):
        corners = tuple(
            (x + shift, y + Fraction(1, 7), z)
            for x, y, z in ((0, 0, 0), (6, 0, 0), (0, 5, 0), (0, 0, 4))
        )
        near = 2**89
        groups = [
            [],
            [((1, 1, 1), shift + 4), ((2, -1, 0), 2 * shift + 1)],
            [((1, 0, 0), shift), ((-1, 0, 0), -shift)],
            [((1, 0, 0), shift), ((0, 7, 0), 1)],
            [((1, 0, 0), shift), ((0, 7, 0), 1), ((0, 0, 1), 0)],
            [((near, 0, 0), near * shift + 1), ((-near, 0, 0), -near * shift - 1)],
            [((1, 0, 0), shift - 1)],
        ]
        for planes, (vertices, edges) in zip(
            groups, spatial_skeletons(corners, groups), strict=True
        ):
            faces = tuple(combinations(corners, 3))
            for plane in planes:
                if faces:
                    faces = geometry._clip(faces, plane, True)
            assert vertices == tuple(sorted({p for f in faces for p in f}))
            assert edges == {
                tuple(sorted((a, b)))
                for f in faces
                for a, b in zip(f[-1:] + f[:-1], f)
                if a != b
            }


@pytest.mark.parametrize('shift', [0, 2**83])
def test_integer_edge_clearance_agrees_with_rational_projection_near_contact(shift):
    from topomt.dfnd.core._homogeneous import clear_between_free_ends, homogeneous

    atlas = geometry.ProbeAtlas([(shift, -shift, 0)], [1], 0)
    for height in (1, 1 + Fraction(1, 2**90), 1 - Fraction(1, 2**90)):
        for left, right in ((-2, 3), (1, 3), (-3, -1)):
            a = (shift + Fraction(left, 5), -shift + height, 0)
            b = (shift + Fraction(right, 7), -shift + height, 0)
            for first, last in ((a, b), (b, a)):
                ha, hb = homogeneous(first), homogeneous(last)
                power = atlas.power(first, 0)
                assert power > 0
                assert clear_between_free_ends(
                    ha, hb, atlas.xyz[0], int(power * ha[3] ** 2)
                ) == atlas.clear_segment(first, last, 0)


def test_exact_neighborhood_rows_survive_growth_eviction_and_replaced_sites(
    monkeypatch,
):
    shift = -(2**83)
    xyz = [(shift + x, (x % 7) - 4, x % 3) for x in range(530)]
    xyz.extend([xyz[0], (shift - 7, -4, 0)])
    atlas = geometry.ProbeAtlas(xyz, [2] * 530 + [5, 4], Fraction(1, 7))
    monkeypatch.setattr(atlas, '_power_cache_budget', 29)
    for ids in ((0, 2), (0, 3, 7), (0, 527, 529, 250), (63, 71), (0, 2)):
        corners = tuple(atlas.xyz[i] for i in ids)
        upper = min(max(atlas.power(p, i) for p in corners) for i in ids)
        all_rows = {i: tuple(atlas.power(p, i) for p in corners) for i in atlas.sites}
        expected = [(i, row) for i, row in all_rows.items() if min(row) <= upper]
        assert list(atlas._corner_values(ids, corners).items()) == expected
        assert atlas._cached_power_count <= atlas._power_cache_budget
    for dx in (0, Fraction(1, 2**97), -Fraction(1, 2**97), 10**36):
        p = (atlas.xyz[0][0] + dx, Fraction(-8, 3), Fraction(2, 7))
        expected = [i for i in atlas.sites if atlas.power(p, i) < atlas.power(p, 10)]
        assert list(atlas._lower_power_sites(p, 10)) == expected
