"""Track a nonmonotone wall passage and the surviving interior bypass."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import displaced_separator as displaced
from devtools.benchlab import oblique_separator as separator
from devtools.benchlab import overhang_pass as study
from devtools.benchlab.surface_pass import CASE
from devtools.reference_validator.verify._interval import _sqrt
from topomt.dfnd import available_dfnd_backends


def test_distinct_contacts_preserve_the_short_northern_band():
    model, cfg = study.fixture()
    result = study.sweep(model, cfg)
    assert [row['gap_count'] for row in result['bands']] == [0, 1, 2, 1, 0, 1, 2]
    lo, hi = map(F, result['bands'][3]['height_band_nm'])
    assert 0 < hi - lo < F(1, 100000)
    assert result['events'][2]['contributors'][0]['atoms'] == [7, 17]
    assert result['events'][3]['contributors'][0]['atoms'] == [6, 17]


def test_vertical_metric_changes_the_extrema_and_edge_events():
    circle = study.Circle(0, F(0), F(0), F(4))
    result = study._sweep_circles(
        [circle], F(-1), F(1), F(-2), F(2), height_metric2=F(4)
    )
    assert [row['gap_count'] for row in result['bands']] == [1, 2, 0, 2, 1]
    assert result['events'][0]['height_nm'] == ['-1', '-1']
    lo, hi = map(F, result['events'][2]['height_nm'])
    assert lo > 0 and lo**2 <= F(3, 4) <= hi**2
    assert result['events'][-1]['height_nm'] == ['1', '1']


def test_circle_pair_intersections_respect_both_metric_weights():
    a = study.Circle(0, F(0), F(0), F(4))
    b = study.Circle(1, F(0), F(2, 3), F(4))
    intersections = list(study._intersections(a, b, F(4), F(9)))
    assert len(intersections) == 2
    assert intersections[0][0].lower > 0 > intersections[1][0].upper
    for y, z in intersections:
        lower, upper = sorted((y.lower**2, y.upper**2))
        assert lower <= F(3, 4) <= upper
        assert z.lower == z.upper == F(1, 3)


def test_translating_edges_create_their_own_contact_heights():
    circle = study.Circle(0, F(0), F(0), F(1))
    result = study._sweep_circles(
        [circle], F(-1, 2), F(1, 2), F(-5, 4), F(5, 4), edge_slope=F(1, 2)
    )
    assert [row['height_nm'] for row in result['events']] == [
        ['-1', '-1'],
        ['-3/5', '-3/5'],
        ['3/5', '3/5'],
        ['1', '1'],
    ]
    assert [row['gap_count'] for row in result['bands']] == [1, 1, 0, 1, 1]


def test_exact_window_endpoints_do_not_add_empty_bands():
    circle = study.Circle(0, F(0), F(1), F(1))
    result = study._sweep_circles([circle], F(-1, 2), F(1, 2), F(0), F(2))
    assert result['boundary_events'] == [
        dict(
            side='lower', height_nm='0', contributors=[dict(kind='extremum', atoms=[0])]
        ),
        dict(
            side='upper', height_nm='2', contributors=[dict(kind='extremum', atoms=[0])]
        ),
    ]
    assert len(result['events']) == 2
    assert [row['gap_count'] for row in result['bands']] == [2, 0, 2]
    for row in result['bands']:
        low, high = map(F, row['height_band_nm'])
        assert low < F(row['height_nm']) < high
    with pytest.raises(ArithmeticError, match='The first opening is outside'):
        separator._transition_heights(
            dict(schedule=result, closures=list(displaced._reclosures(result)))
        )


@pytest.mark.parametrize('at_lower', [False, True])
@pytest.mark.parametrize('use_upper_bound', [False, True])
def test_uncertain_event_touching_window_limit_still_abstains(
    at_lower, use_upper_bound
):
    circle = study.Circle(0, F(0), F(0), F(2))
    interval = _sqrt(F(2), 128)
    height = interval.upper if use_upper_bound else interval.lower
    low, high = (height, F(2)) if at_lower else (F(0), height)
    with pytest.raises(
        ValueError, match='A sweep limit intersects a critical height enclosure'
    ):
        study._sweep_circles([circle], F(-2), F(2), low, high)


def test_frozen_overhang_reference_and_all_band_routes():
    ref = study.read_reference()
    assert study.reference() == ref
    raw = (CASE / 'overhang_observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '42bea6d44cbd687cfe035c96965ac966deaa6ca15b482710641072a2762c8a34'
    )
    saved = json.loads(gzip.decompress(raw))
    assert [len(routes) for routes in saved['traced_routes']] == [0, 1, 2, 1, 0, 1, 2]
    assert [r['connected'] for r in saved['registered']] == [
        r['connected'] for r in ref['slabs']
    ]
    assert ref['capped_at_closure']['inventory'] == [1, 2]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_slices_close_while_the_capped_interior_remains_connected(backend):
    ref = study.read_reference()
    row = study.observe(ref, backend=backend)
    assert [c['connected'] for c in row['registered']] == [
        False,
        True,
        False,
        True,
        True,
    ]
    assert row['full_passage']['status'] == 'connected'
    assert ref['capped_at_closure']['connected']
