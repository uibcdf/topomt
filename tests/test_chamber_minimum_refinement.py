import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.chamber_minimum_refinement import (
    ADJACENT_CASE,
    CASE,
    _retain_intervals,
    swept_fit,
)
from devtools.reference_validator.model import Atom, Box, Model, point


def test_refinement_retains_all_equal_minimizers_and_discards_outer_ranges():
    # The oracle emulates an exact exclusion test for two equal minima.
    points = [F(1, 3), F(2, 3)]

    def excludes(a, b):
        return all(not a <= x <= b for x in points)

    result = _retain_intervals([(F(0), F(1))], excludes)
    for _ in range(4):
        children = [
            (x, y) for a, b in result for x, y in ((a, (a + b) / 2), ((a + b) / 2, b))
        ]
        result = _retain_intervals(children, excludes)
    assert result == [(F(5, 16), F(3, 8)), (F(5, 8), F(11, 16))]


def test_swept_probe_requires_one_lateral_point_for_the_whole_slab():
    domain = Box(point((-2, -2, -2)), point((2, 2, 2)))
    source = Model((Atom(0, point((0, 0, 0)), F(1, 2)),), F(1, 2), domain, '0' * 64)
    assert swept_fit(source, 0, (F(3, 4), F(3, 2)), F(1, 2), F(1, 2))
    assert swept_fit(source, 0, (F(-3, 2), F(-3, 4)), F(1, 2), F(1, 2))
    assert not swept_fit(source, 0, (F(-3, 2), F(3, 2)), F(1, 2), F(1, 2))


def test_shifted_chamber_archive_preserves_every_certified_minimum():
    raw = (CASE / 'reference_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '1dceb5a365e59a2c07e545c7df91cbfaf8bec643e699ea3ac0ed3058fb2b5306'
    )
    reference = json.loads(gzip.decompress(raw))
    refined = (CASE / 'refinement_v1.json.gz').read_bytes()
    assert sha256(refined).hexdigest() == reference['predictions_sha256']
    witnesses = []
    for case in reference['cases'].values():
        for phase in case['phases'].values():
            for arm in phase.values():
                assert not arm['missing']
                witnesses.extend(arm['rows'])
    assert len(witnesses) == 63
    assert all(w['accepted'] and F(w['width_nm']) <= F(1, 256) for w in witnesses)
    assert (
        reference['cases']['shifted']['targets']['east'][0]['distance_nm'] == '35/128'
    )
    assert (
        reference['held_out_hull']['geometry_qualified']
        and reference['held_out_hull']['native_agrees']
    )


def test_terminal_width_resolves_the_opposite_decisions_at_the_first_section():
    source = (ADJACENT_CASE / 'sustained_width_v1.json.gz').read_bytes()
    assert (
        sha256(source).hexdigest()
        == '0f90724bc516f740b4560209e3c19fdce17b864e8c684655321169aef0a0214b'
    )
    cases = json.loads(gzip.decompress(source))['cases']
    assert cases['moved']['sections'][0]['relation'] == 'wider_than_arm'
    assert cases['moved']['sections'][1]['relation'] == 'at_most_arm_width'
    for name in ('serial', 'adjacent', 'shifted'):
        assert cases[name]['sections'][0]['relation'] == 'at_most_arm_width'
