"""Check the rank and geometric residual of the approach-axis fit."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.corridor_core import fit_approaches, proposed_boundaries
from devtools.benchlab.junction_reference import LAB, Y
from devtools.reference_validator.model import point


def test_three_approach_lines_localize_a_displaced_center():
    center = point((F(1, 4), -F(1, 4), 0))
    lines = [(point((x, -F(1, 4), 0)), (1, 0, 0)) for x in (-2, -1)]
    lines += [(point((F(1, 4), 1, 0)), (0, -2, 0))]
    assert fit_approaches(lines) == (center, (0, 0, 0))


def test_parallel_lines_leave_the_center_unresolved():
    lines = [(point((0, y, 0)), (1, 0, 0)) for y in (0, 1, 2)]
    assert fit_approaches(lines) is None


def test_reported_offsets_are_perpendicular_physical_distances():
    lines = [
        (point((0, 0, 0)), (1, 0, 0)),
        (point((0, 0, 0)), (0, 1, 0)),
        (point((1, 1, 0)), (0, 0, 2)),
    ]
    assert fit_approaches(lines) == (
        point((F(1, 2), F(1, 2), 0)),
        (F(1, 4), F(1, 4), F(1, 2)),
    )


def test_boundary_station_stays_inside_the_last_checked_segment():
    fit = dict(
        center_nm=['0', '0', '0'],
        routes={1: dict(points_nm=[['2', '0', '0'], ['1', '0', '0'], ['0', '0', '0']])},
    )
    assert proposed_boundaries(F(1, 4), fit, 2) == [(point((F(1, 2), 0, 0)), (1, 0, 0))]
    assert proposed_boundaries(F(1, 4), fit, 4) is None


def test_geometric_fits_exclude_the_y_satellites_and_support_new_cuts():
    record = json.loads(
        gzip.decompress((LAB / Y / 'corridor_core_235_v1.json.gz').read_bytes())
    )
    data = record['results']
    assert len(data['localization']) == 2
    assert all(r['meets_location_budget'] for r in data['localization'].values())
    satellites = [
        p for pieces in data['frozen_cuts']['assignments'].values() for p in pieces
    ]
    assert len(satellites) == 3 and all(not p['contained_fits'] for p in satellites)
    cut = data['proposed_cuts']
    assert len(cut['gate']['extents']) == 4
    assert all(
        len(pieces) == 1
        and pieces[0]['contains_fit']
        and pieces[0]['contains_construction']
        for pieces in cut['anchors_in_admitted_centers'].values()
    )


def test_the_dogleg_retains_three_openings_and_rejects_the_straight_fits():
    receipt = LAB / 'unequal_arm_junction/corridor_core_dogleg_v1.json.gz'
    row = json.loads(gzip.decompress(receipt.read_bytes()))['results']
    assert len(row['independent']['openings']) == 3
    assert row['prediction']['status'] == 'unresolved_fit'
    assert {x['status'] for x in row['prediction']['fits'].values()} == {
        'approaches_do_not_converge'
    }
    assert row['localization'] == {}
