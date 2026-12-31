"""Qualify exact frames and free transitions on a folded physical mouth."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.folded_mouth_frames import FaceFrame, free_edge
from devtools.reference_validator.model import Box, Model, point


def test_oblique_chart_preserves_points_and_squared_lengths():
    a, b, c = (point(p) for p in ((0, 0, 0), (1, 1, 0), (0, 1, 1)))
    frame = FaceFrame.from_face((1, -1, 1, 0), (a, b, c))
    uv = frame.project(c)
    assert frame.lift(uv) == c
    assert frame.distance_squared(frame.project(b), uv) == 2
    assert frame.distance_squared(frame.project(a), uv) == 2


def test_an_atomic_edge_requires_positive_clearance_and_positive_length():
    hull = Box(point((0, -1, -1)), point((10, 1, 1)))
    a, b = point((0, 0, 0)), point((10, 0, 0))
    opened = Model.from_spheres([(5, 0, 0)], [F(1)], F(0), domain=hull)
    covered = Model.from_spheres([(5, 0, 0)], [F(5)], F(0), domain=hull)
    lower, upper = free_edge(opened, a, b)
    assert len(lower) == len(upper) == 2
    assert lower[0][1] <= F(2, 5) <= upper[0][1]
    assert lower[1][0] >= F(3, 5) >= upper[1][0]
    assert free_edge(covered, a, b) == ([], [])


def test_folded_opening_keeps_its_mouth_and_checked_transitions():
    case = STUDIES / 'edge_cavity'
    with gzip.open(case / 'folded_mouth_frames_v1.json.gz', 'rt') as stream:
        folded, oblique = json.load(stream)['profiles']

    assert [len(row['planes']) for row in (folded, oblique)] == [3, 1]
    assert all(
        row['families'] == {'pocket': 1, 'mouth': 1} for row in (folded, oblique)
    )
    assert len(folded['folds']) == 2 and not oblique['folds']
    for join in folded['folds']:
        assert F(join['certified_length_nm'][0]) > 0
        assert all(F(area) > 0 for area in join['area_lower_nm2'])
        assert join['public_status'] == 'measured'
        assert join['interior_chord']
    route = folded['surface_route']
    assert route['public_status'] == 'measured'
    assert len(set(route['plane_order'])) == 3


def test_chart_transfer_reports_the_two_probes_actually_used():
    case = STUDIES / 'edge_cavity'
    sibling = STUDIES / 'tapered_oblique_trench'
    reference = json.loads((case / 'reference_v1.json').read_text())['profiles']
    with gzip.open(sibling / 'mouth_charts_v1.json.gz', 'rt') as stream:
        transfer = json.load(stream)['folded']
    with gzip.open(case / 'folded_mouth_frames_v1.json.gz', 'rt') as stream:
        assert transfer == json.load(stream)['profiles']
    text = (sibling / 'inferred_windows.md').read_text()
    assert len(transfer) == 2
    for observed, expected in zip(transfer, reference, strict=True):
        assert observed['model_sha256'] == expected['checked_center_hull_model_sha256']
        probe = expected['probe_angstroms']
        assert observed['probe_angstrom'] == probe
        summary = f'| {probe} | {len(observed["planes"])} | {len(observed["folds"])} |'
        assert summary in text
