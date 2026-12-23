"""Check conservative shape spans and the independently certified local closure."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.local_wet_shape import wall_band
from devtools.reference_validator.model import Box, Model, point


def test_wall_band_bounds_cover_the_full_edge():
    box = Box(point((-3, -3, -3)), point((3, 3, 3)))
    model = Model.from_spheres([point((0, 0, 0))], [F(3, 4)], F(1, 4), domain=box)
    a, b = point((-F(1, 2), 0, 2)), point((F(1, 2), 0, 2))
    down = point((0, 0, -1))
    lo, hi = wall_band(model, a, b, point((0, 0, 0)), down)
    assert lo == 1
    assert F(113, 100) < hi < F(114, 100)
    lo, hi = wall_band(model, a, b, point((0, F(1, 2), 0)), down)
    assert lo == 1
    assert F(129, 100) < hi < F(130, 100)


def test_frozen_shape_records_distinguish_a_mixed_feature():
    path = STUDIES / 'wet_morphology_controls' / 'local_shape_v1.json.gz'
    with gzip.open(path, 'rt') as handle:
        records = json.load(handle)
    by_case = {r['case']: r for r in records['shape']}
    assert {'groove_candidate', 'cleft_candidate'} <= {
        run['shape'] for run in by_case['stepped_floor']['accepted_runs']
    }
    assert not by_case['compact']['accepted_runs']
    assert by_case['transition']['summary'] == 'unresolved'
    assert by_case['shallow']['summary'] == 'groove_candidate'
    assert by_case['deep']['summary'] == 'cleft_candidate'


def test_frozen_separator_keeps_one_lobe_open_and_the_other_enclosed():
    path = STUDIES / 'wet_morphology_controls' / 'local_closure_v1.json.gz'
    with gzip.open(path, 'rt') as handle:
        record = json.load(handle)
    assert len(record['covered_planes']) == 6
    assert F(record['persistent_enclosed_nm3']) > 0
    left, right = record['profiles']['left'], record['profiles']['right']
    assert left[0]['component_id'] == right[0]['component_id']
    assert all(row['access'] == 'enclosed' for row in left[1:])
    assert all(row['access'] == 'open' for row in right)
