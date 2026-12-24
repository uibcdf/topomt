"""Protect the whole-ribbon proof and its reported scope."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.folded_course_transfer import swept_margin, triangle_distance2
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free


def test_triangle_distance_selects_the_face_or_its_boundary():
    a, b, c = (point(p) for p in ((0, 0, 0), (2, 0, 0), (0, 2, 0)))
    assert triangle_distance2(point((F(1, 2), F(1, 2), 2)), a, b, c) == 4
    assert triangle_distance2(point((2, 2, 0)), a, b, c) == 2
    assert triangle_distance2(point((1, 1, 0)), a, b, b) == 1


def test_clear_end_paths_can_sweep_through_an_atom():
    box = Box(point((-2, -2, -2)), point((2, 2, 2)))
    model = Model.from_spheres([point((0, 0, 0))], [F(1, 8)], F(1, 8), domain=box)
    a, b, c, d = (point(p) for p in ((-1, 0, -1), (1, 0, -1), (-1, 0, 1), (1, 0, 1)))
    assert segment_is_free(model, a, b) and segment_is_free(model, c, d)
    margin, atoms = swept_margin(model, a, b, c, d)
    assert margin == -F(1, 16)
    assert len(atoms) == 1


def test_replay_keeps_original_public_ownership_and_marks_lost_coverage():
    path = STUDIES / 'wet_morphology_controls' / 'folded_course_transfer_v1.json.gz'
    with gzip.open(path, 'rt') as stream:
        receipt = json.load(stream)
    for row in receipt['corner'] + receipt['grooves']:
        assert row['parent'] == 'POC-1' and row['mouth'] == 'MOU-1'
        assert row['result_key']
        for layer in row['transfers']:
            total = F(layer['course_length_nm'][1])
            longest = F(layer['longest_clear_nm'][0])
            certified = F(layer['clear_length_nm'][0])
            assert 0 <= longest <= certified <= total
            if layer['longest_public_route']:
                assert layer['longest_public_route']['status'] == 'measured'
    (folded,) = [row for row in receipt['corner'] if row['planes'] == 3]
    near, deeper = folded['transfers'][:2]
    assert all(chord['route'] for chord in near['folds'])
    assert all(
        chord['blockers'] and chord['route'] is None for chord in deeper['folds']
    )
    assert F(0) < F(deeper['clear_length_nm'][0]) < F(near['clear_length_nm'][0])


def test_the_matched_station_distinguishes_the_roof_and_floor():
    path = STUDIES / 'wet_morphology_controls' / 'folded_course_transfer_v1.json.gz'
    with gzip.open(path, 'rt') as stream:
        rows = json.load(stream)['grooves']
    (covered,) = [
        row
        for row in rows
        if row['case'] == 'covered' and F(row['probe_nm']) == F(0.14)
    ]
    settings = {layer['scale']: layer for layer in covered['transfers']}
    clear = settings['1/32']
    assert clear['clear_length_nm'] == clear['course_length_nm']
    assert clear['exit']['endpoint_opening'] == covered['opening']
    assert not clear['exit']['direct_up']
    assert clear['exit']['matched_open_measurements']['direct_up']
    assert settings['1/16']['exit']['status'] == 'station_transfer_blocked'
    assert settings['1/16']['exit']['matched_open_transfer']
    assert settings['-1/16']['exit']['status'] == 'station_transfer_blocked'
    assert not settings['-1/16']['exit']['matched_open_transfer']
