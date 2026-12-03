"""Local probe connectivity with molecular radii and all supplied obstacles."""

import sqlite3
from contextlib import closing
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import pytest

from devtools.benchlab.tetrahedron_connectivity import (
    count_edge_intervals,
    count_regions,
    pair_covers_section,
)
from devtools.reference_validator.model import Model, Tetrahedron, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.geometry import segment_is_free

GATES = [(0, -2, 0), (0, 2, 0), (-8, 0, 2), (8, 0, 2)]
DETOUR = [(0, 0, 0), (0, 0, 6), (-8, 3, 0), (8, 3, 0)]
SIX = [(7, 0, 0), (0, 7, 0), (0, 0, 7), (3, 3, 3)]
REGULAR = [(3, 3, 3), (3, -3, -3), (-3, 3, -3), (-3, -3, 3)]
CARBON = [170] * 4
MIXED = [170, 155, 152, 180]  # C, N, O, S in hundredths of an angstrom.


def model_for(vertices, radii, probe):
    coords = [point([Fraction(x, 10) for x in v]) for v in vertices]
    return Model.from_spheres(
        coords,
        [Fraction(r, 1000) for r in radii],
        Fraction(probe, 1000),
        domain=Tetrahedron(tuple(coords[:4])),
    )


@pytest.mark.parametrize('radii', [CARBON, MIXED])
@pytest.mark.parametrize(
    ('vertices', 'probe', 'expected'),
    [
        (GATES, 100, 1),
        (GATES, 140, 2),
        (DETOUR, 140, 1),
        (SIX, 100, 1),
        (SIX, 140, 6),
        (REGULAR, 140, 1),
        (REGULAR, 600, 0),
    ],
)
def test_isolated_counts_against_independent_3d_checker(
    vertices, radii, probe, expected
):
    model = model_for(vertices, radii, probe)
    count, method = count_regions(model)
    assert (
        count == expected == verify(model, topology_certificate(model))['n_components']
    )
    assert method in {'power_bound', 'power_center', 'visible_faces'}


@pytest.mark.parametrize('radii', [CARBON, MIXED])
def test_same_six_edge_counts_can_have_different_interior_connectivity(radii):
    for vs, expected_regions, covered in [(GATES, 2, True), (DETOUR, 1, False)]:
        model = model_for(vs, radii, 140)
        a, b, c, d = model.domain.vertices
        mid = point([(x + y) / 2 for x, y in zip(c, d)])
        assert [
            count_edge_intervals(model, edge) for edge in combinations((a, b, c, d), 2)
        ] == [0, 1, 1, 1, 1, 2]
        assert pair_covers_section(model, (a, b, mid), model.atoms[:2]) is covered
        assert count_regions(model)[0] == expected_regions
    small = model_for(GATES, radii, 100)
    a, b, c, d = small.domain.vertices
    mid = point([(x + y) / 2 for x, y in zip(c, d)])
    assert count_edge_intervals(small, (c, d)) == 1
    assert not pair_covers_section(small, (a, b, mid), small.atoms[:2])


@pytest.mark.parametrize('radii', [CARBON, MIXED])
def test_opposite_edge_intervals_connect_via_the_interior_of_detour(radii):
    model = model_for(DETOUR, radii, 140)
    # Exact nm coordinates. The endpoints lie on the edge joining vertices 3 and 4.
    route = [
        point([Fraction(x, 100) for x in v])
        for v in [(-40, 30, 0), (-30, 14, 29), (30, 14, 29), (40, 30, 0)]
    ]
    assert not segment_is_free(model, route[0], route[-1])
    assert all(segment_is_free(model, a, b) for a, b in zip(route, route[1:]))


def test_additional_atom_dominating_power_center_requires_full_geometry():
    model = model_for([*REGULAR, (0, 0, 0)], [*MIXED, 200], 140)
    count, method = count_regions(model)
    assert method == 'power_cells'
    assert count == verify(model, topology_certificate(model))['n_components']


def test_tangent_atom_splits_strict_edge_interval_at_one_point():
    a, b = point((-1, 0, 0)), point((1, 0, 0))
    tetra = Tetrahedron((a, b, point((0, 2, 0)), point((0, 0, 2))))
    model = Model.from_spheres([(0, 1, 0)], [1], 0, domain=tetra)
    assert count_edge_intervals(model, (a, b)) == 2


@pytest.mark.parametrize(
    ('probe', 'expected'), [(290, (1, 'power_center')), (300, (0, 'power_bound'))]
)
def test_power_center_on_face_and_exact_closure(probe, expected):
    # All four centers are 5 Å from the origin, which lies in the base face.
    vertices = [(5, 0, 0), (-3, 4, 0), (-3, -4, 0), (0, 0, 5)]
    model = model_for(vertices, [200] * 4, probe)
    assert count_regions(model) == expected
    assert verify(model, topology_certificate(model))['n_components'] == expected[0]


def test_separator_checkpoint_preserves_missed_splits_and_face_incidence():
    catalog = (
        Path(__file__).resolve().parents[1]
        / 'devguide/DFND/corrections/tetrahedra.sqlite3'
    )
    with closing(sqlite3.connect(f'{catalog.as_uri()}?mode=ro', uri=True)) as db:
        assert db.execute("""
            SELECT cohort, count(*), sum(n_regions > 1),
                   sum(pair_lower_bound > 1), sum(separator_lower_bound > 1)
            FROM cohorts GROUP BY cohort ORDER BY cohort
        """).fetchall() == [('benchlab', 83, 22, 14, 22), ('holdout', 100, 10, 4, 5)]
        assert db.execute("""
            SELECT face, patch, region_id FROM face_to_region
            WHERE system = 'separated_gates' AND tetrahedron = '1-2-3-5'
              AND probe_angstrom = 1.4 ORDER BY face, patch
        """).fetchall() == [
            ('1-2-3', 1, 1),
            ('1-2-5', 1, 2),
            ('1-3-5', 1, 1),
            ('1-3-5', 2, 2),
            ('2-3-5', 1, 1),
            ('2-3-5', 2, 2),
        ]
        # Distinct reference sign vectors expose a missed witness. An empty
        # vector on both regions exposes a case with no candidate separator.
        assert db.execute("""
            SELECT c.system, count(DISTINCT r.side_vector), min(r.side_vector = '[]')
            FROM cohorts c JOIN region r ON r.cell_id = c.id
            WHERE c.cohort = 'holdout' AND c.n_regions > 1 AND c.separator_lower_bound < 2
            GROUP BY c.system ORDER BY c.system
        """).fetchall() == [
            ('holdout_001', 2, 0),
            ('holdout_023', 1, 1),
            ('holdout_085', 2, 0),
            ('holdout_096', 2, 0),
            ('holdout_098', 2, 0),
        ]
