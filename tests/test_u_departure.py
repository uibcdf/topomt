"""A physical exit must survive an actual restriction to the transverse slab."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import u_departure_reference as ref
from devtools.benchlab import u_section_reference as base
from devtools.reference_validator.model import record_digest


def test_geometry_distinguishes_attainment_from_approach():
    rows = ref.predict(base.model('window'))
    assert (
        record_digest(rows)
        == '8eebf58fe0e2de8f3bcf1b54766ef8e3fece6cf49dc51a765fbc506edba5aae1'
    )
    assert len(rows) == 8
    for key, row in rows.items():
        assert set(row) == {'left', 'right', 'side'}
        for mouth, r in row.items():
            lo, hi = map(F, r['distance_nm'])
            assert 0 <= lo <= hi < lo + F(1, 10**20)
            assert hi <= F(r['witness_distance_upper_nm']) < lo + F(1, 10**9)
            if mouth != 'side':
                assert r['attained'] == key.endswith('horizontal')
            else:
                assert r['attained'] == (hi == 0)
    for key, value in (
        ('left/5.5/horizontal', 0.416916),
        ('right/5.5/horizontal', 0.416916),
        ('left/7.5/horizontal', 1.416916),
        ('right/7.5/horizontal', 0),
        ('left/5.5/low', 0),
    ):
        assert 10 * float(F(rows[key]['side']['distance_nm'][0])) == pytest.approx(
            value, abs=1e-6
        )
    assert F(rows['left/5.5/high']['side']['distance_nm'][0]) > 0
    with pytest.raises(ValueError):
        ref.predict(base.model('original'))
