"""Challenge the orientation of a transverse cut in the side-window U."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import u_section_reference as base
from devtools.benchlab import u_tilt_reference as ref
from devtools.reference_validator.model import Box, point, record_digest


@pytest.fixture(scope='module')
def model():
    return base.model('window')


def test_bounded_band_needs_both_lip_and_central_row(model):
    band = ref.band(model)
    assert set(band) == {'lip', 'central'}
    lo, hi = [tuple(map(F, x['slope'])) for x in band.values()]
    assert 0 < lo[0] < lo[1] < F(1, 16) < hi[0] < hi[1] < F(1, 4)
    for row in band.values():
        a, b = map(F, row['half_span_nm'])
        assert F('0.04') < a < b < F('0.12')
        assert b - a < F('1e-11')
    # One of the defining pairs is absent.
    changed = replace(
        model,
        atoms=tuple(a for a in model.atoms if a.center != (0, F(0.15), F(0.9))),
        domain=Box(point([-1, -1, 0]), point([1, 1, 2])),
    ).with_center_hull()
    with pytest.raises(ValueError, match='Incomplete barrier'):
        ref.band(changed)


def test_independent_cuts_cover_an_obstructed_window_and_terminal_access(model):
    path = base.path(model)
    rows = ref.trials(model, path)
    controls = base.targets('window', model)
    assert len(rows) == 44
    assert record_digest(rows) == ref.PREDICTIONS
    for arm in ('left', 'right'):
        for z in ('5.5', '6', '7.5', '9.5'):
            horizontal = rows[f'{arm}/{z}/horizontal']
            target = controls['z' + z]
            assert horizontal['reachable'] == target['reachable'][arm]
            assert horizontal['present'] == target['present']
            for span in ('16', '8'):
                assert (
                    rows[f'{arm}/{z}/L{span}']['position_nm']
                    == horizontal['position_nm']
                )
        assert rows[f'{arm}/11.9/L3']['reachable'] == [arm]
        other = 'right' if arm == 'left' else 'left'
        assert other in rows[f'{arm}/5.1/L8']['present']
        assert other not in rows[f'{arm}/5.1/L8']['reachable']
    assert rows['left/5.5/low']['reachable'] == ['side']
    assert rows['left/5.5/high']['reachable'] == []
    for key, expected in [('lip', [[], ['side']]), ('central', [['side'], []])]:
        assert [
            rows['left/5.5/' + key + suffix]['reachable'] for suffix in ('-', '+')
        ] == expected


def test_reference_refuses_an_unproved_barrier(model, monkeypatch):
    monkeypatch.setattr(base, '_covered', lambda *args: False)
    with pytest.raises(ValueError, match='barrier'):
        ref.predict(model, (-base.X, F(0), F('0.55')), (0, 0, 1))
