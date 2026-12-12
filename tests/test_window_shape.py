"""Analytic and matched controls for section anisotropy in a chamber."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab import section_moments as moments
from devtools.benchlab import window_shape as study
from devtools.reference_validator.verify._interval import _exact, _Interval, _pi


def test_translated_rectangle_keeps_centered_variances():
    # Width four and height two give (16-4)/(16+4) at any location.
    for x, y in [(0, 0), (3, -6), (-5, 2)]:
        raw, _ = moments.integrate((F(x), F(x + 4), F(y), F(y + 2)), (), depth=0)
        assert raw[0] == _exact(8)
        assert raw[1] == _exact(8 * (x + 2))
        assert raw[5] == _exact(8 * (x + 2) * (y + 1))
        assert moments.elongation(raw) == _exact(F(3, 5))


def test_off_axis_hole_in_square_encloses_all_six_moments():
    # The circular hole has both first moments and a negative product moment.
    x, y, r = F(1, 4), F(-1, 3), F(1, 2)
    disk = _pi(50) * _exact(r * r)
    expected = [
        _exact(4) - disk,
        _exact(-x) * disk,
        _exact(-y) * disk,
        _exact(F(4, 3)) - disk * _exact(x * x + r * r / 4),
        _exact(F(4, 3)) - disk * _exact(y * y + r * r / 4),
        _exact(-x * y) * disk,
    ]
    last = None
    for depth in (5, 8, 10):
        raw, box = moments.integrate(
            (F(-1), F(1), F(-1), F(1)), ((x, y, r * r),), depth=depth
        )
        assert box == (-1, 1, -1, 1)
        for v, exact in zip(raw, expected, strict=True):
            assert v.lower <= exact.lower <= exact.upper <= v.upper
        if last is not None:
            assert all(
                a.lower <= b.lower <= b.upper <= a.upper
                for a, b in zip(last, raw, strict=True)
            )
        last = raw
    assert last is not None
    bound = moments.elongation(last)
    analytic = moments.elongation(expected)
    assert bound is not None and analytic is not None
    assert bound.lower <= analytic.lower <= analytic.upper <= bound.upper
    assert bound.lower > 0


def test_rotation_needs_the_cross_term_and_a_positive_trace():
    # A rotated ellipse can have identical axial variances.
    vals = [_exact(x) for x in (1, 0, 0, 2, 2, 1)]
    assert moments.elongation(vals) == _exact(F(1, 2))
    assert moments.elongation([_exact(0)] * 6) is None


def test_quarter_turn_checks_hidden_constraints_and_clipping():
    disks = tuple(
        (F(x + 1), F(y), F(25, 4)) for x, y in ((3, 0), (-3, 0), (0, 3), (0, -3))
    )
    box = (F(0), F(2), F(-1), F(1))
    assert moments.quarter_turn(box, disks, F(3)) == (1, 0)
    assert moments.quarter_turn(box, disks, F(3, 2)) is None
    # The extra disk misses this rectangle but intersects its rotated image.
    short = (F(0), F(2), F(-3, 4), F(3, 4))
    extra = (F(1), F(1), F(1, 32))
    assert moments.quarter_turn(short, disks + (extra,), F(3)) is None


def test_selector_distinguishes_proven_ties_from_interval_overlap():
    zero, high = _exact(0), _exact(F(1, 3))
    assert study.choose([high, zero]) == ('strict', [2], 2)
    assert study.choose([zero, high, zero]) == ('tie', [1, 3], 1)
    assert study.choose([_Interval(F(0), F(1, 4)), zero, high]) == (
        'overlap',
        [1, 2],
        None,
    )
    assert study.choose([None, zero]) == ('unresolved', [1, 2], None)


def test_factorial_edits_change_only_the_registered_radii():
    models = study.matched()
    original = models['baseline']

    def diff(m):
        assert m.domain == original.domain
        return {
            (a.center, a.radius, b.radius)
            for a, b in zip(original.atoms, m.atoms, strict=True)
            if a != b
        }

    h = F(1, 4)
    extended = {((h, 0, z), F(1, 8), F(1, 16)) for z in (-h, h)}
    tight = {
        ((3 * h, i * h, j * h), F(1, 8), F(9, 64))
        for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1))
    }
    assert diff(models['extended']) == extended
    assert diff(models['tight']) == tight
    assert diff(models['both']) == extended | tight
    assert diff(models['one_side']) == {((h, -h, 0), F(1, 8), F(17, 128))}


def _evidence():
    raw = (study.CASE / 'window_shape_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '5bca98daaddb0ab05a28f850e264d596ed45235d29f1796350b6c42d01de7498'
    )
    return json.loads(gzip.decompress(raw))


def test_replay_shape_and_native_topology_against_frozen_reference():
    reference = _evidence()
    assert reference['scientific_attribution']['references']
    assert reference['protocol_sha256'] == study.PROTOCOL
    controls = study.matched()
    assert study.predictions(controls) == reference['cases']
    for name, source in controls.items():
        row = reference['checks'][name]
        assert row['hull']['model_sha256'] == source.digest
        assert row['qualified_geometry'] and row['native_agrees']
        assert study._four_distinct(row['chamber']) and study._center_mouths(
            row['hull']
        )
        _, tips, _ = study._serial_landmarks(source)
        assert study._native(source, tips) == row['dfnd']
        assert row['dfnd']['public_families'] == {'channel': 1, 'mouth': 4}


def test_two_misses_share_the_same_local_shape_after_translation():
    cases = _evidence()['cases']
    failures = {
        (k, n)
        for k, c in cases.items()
        for n, a in c['arms'].items()
        if a['matches'] is not True
    }
    assert failures == {('one_side', 'east'), ('offset_pair', 'west')}

    def patch(name, arm, shift):
        section = cases[name]['arms'][arm]['sections'][0]
        a, b, c, d = map(F, section['support_box_nm'])
        assert max(abs(a), abs(b), abs(c), abs(d)) < F(1, 8)
        active = set()
        for disk in section['disks_nm_nm_nm2']:
            x, y, q = map(F, disk)
            if max(a - x, x - b, F()) ** 2 + max(c - y, y - d, F()) ** 2 <= q:
                active.add((x + shift, y, q))
        return (a + shift, b + shift, c, d), active

    assert patch('one_side', 'east', 0) == patch('offset_pair', 'west', F(7, 128))
    sections = cases['baseline']['arms']['east']['sections']
    assert len(sections) == 3
    assert all(s['disks_nm_nm_nm2'] == sections[0]['disks_nm_nm_nm2'] for s in sections)


def test_remeshing_cannot_resolve_east_tie_or_displace_north_minimum():
    cases = _evidence()['cases']
    for name in ('original', *study.branch_mesh.spec()['single_insertions']):
        arms = cases[name]['arms']
        assert arms['east']['possible_nm'] == ['1/4', '1/2', '3/4']
        assert arms['east']['rule'] == 'tie'
        assert arms['north']['possible_nm'] == ['1/2']
        assert arms['north']['rule'] == 'strict'
