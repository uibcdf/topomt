"""Test mirrored, connected volumes for the chamber windows in BenchLab."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import window_sides as study
from devtools.benchlab.local_chamber_windows import _sleeve, _span
from devtools.reference_validator.model import Atom, point
from devtools.reference_validator.verify._interval import _exact, _Interval

H = F(1, 4)
L = F(3, 16)


def test_contrast_uses_monotone_endpoints_and_reverses_sign():
    inner = _Interval(F(2), F(4))
    outer = _Interval(F(1), F(3))
    assert study.contrast(inner, outer) == _Interval(F(-1, 5), F(3, 5))
    assert study.contrast(outer, inner) == _Interval(F(-3, 5), F(1, 5))
    assert study.contrast(inner * _exact(10), outer * _exact(10)) == study.contrast(
        inner, outer
    )
    with pytest.raises(ValueError, match='positive'):
        study.contrast(_exact(0), outer)


def test_selection_requires_dominance_positive_sign_and_complete_pairs():
    a, b = _Interval(F(1, 5), F(1, 3)), _Interval(F(1, 3), F(1, 2))
    assert study.choose([H, 2 * H], [a, b]) == ('overlap', ['1/4', '1/2'], None)
    assert study.choose([H, 2 * H], [a, None]) == ('missing', ['1/4', '1/2'], None)
    assert study.choose([H, 2 * H], [_exact(0), _exact(-1)]) == (
        'nonpositive',
        ['1/4'],
        None,
    )
    assert study.choose([H], [_Interval(F(-1, 2), F(1, 2))]) == (
        'uncertain',
        ['1/4'],
        None,
    )
    assert study.choose([H, 2 * H], [a, _exact(F(1, 2))]) == (
        'selected',
        ['1/2'],
        '1/2',
    )


def test_constant_tube_and_short_arm_never_turn_missing_length_into_a_window():
    tube = study.tube()
    arm = study.profile(tube, 'east', [H, 2 * H, 3 * H], L, {})
    assert arm['selected_nm'] is None
    assert len(arm['possible_nm']) == 3
    for plane in arm['planes']:
        assert F(plane['contrast'][0]) <= 0 <= F(plane['contrast'][1])
    short = study.profile(study.reserved_model('short'), 'east', [H], L, {})
    assert short['status'] == 'missing'
    assert short['planes'][0]['reason'] == 'outside'
    assert short['selected_nm'] is None


def test_side_excludes_disconnected_volume_and_split_plane_is_rejected():
    # At mid-length the excluded disk covers the whole square, leaving
    # four free corners on each end, including the supplied witness.
    sphere = Atom(50, point((H + L / 2, 0, 0)), F(23, 128) - study.PROBE)
    model = replace(study.tube(), atoms=(sphere,))
    anchor = point((H, H / 2, H / 2))
    row = study.side(model, 0, 1, L, anchor, {})
    assert F(row['volume_nm3'][1]) < F(row['all_free_volume_nm3'][0])
    band = study.profile(model, 'east', [H], L, {})
    assert band['planes'][0]['reason'] == 'patch_count'
    assert band['status'] == 'missing'


@pytest.mark.parametrize(('arm', 'axis', 'sign'), [('north', 1, 1), ('west', 0, -1)])
def test_reoriented_clips_agree_with_untransformed_solver(arm, axis, sign):
    m = (
        study.reserve()
        if arm == 'north'
        else study.two_offset_windows.model(float(study.PROBE))
    )
    (row,) = study.profile(m, arm, [H], L, {})['planes']
    p = point(list(map(F, row['witness_nm'])))
    assert p[axis] == sign * H
    if arm == 'west':
        assert p[1] != 0
    for name, d in [('inner', -sign), ('outer', sign)]:
        check = _span(m, _sleeve(axis, p[axis], p[axis] + d * L), p)
        a, b = map(F, row[name]['volume_nm3'])
        c, e = map(F, check['volume_nm3'])
        assert max(a, c) <= min(b, e)


def test_transfer_changes_only_one_radius_at_the_second_station():
    original = study.matched()['both']
    modified = study.transfer()
    assert original.domain == modified.domain
    edits = [
        (a, b) for a, b in zip(original.atoms, modified.atoms, strict=True) if a != b
    ]
    ((before, after),) = edits
    assert before.center == (2 * H, -H, 0)
    assert after == replace(before, radius=F(17, 128))
