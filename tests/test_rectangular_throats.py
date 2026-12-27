"""Test a reserved boundary with one, two tied or two unequal throats."""

from fractions import Fraction as F
from itertools import pairwise
from math import inf, nextafter

import pytest

from devtools.benchlab import rectangular_throats as study


@pytest.mark.parametrize('case', ['single', 'tied', 'unequal'])
def test_transverse_limit_and_side_coverage(case):
    source = study.model(case)
    assert source.probe == F(39, 256)
    assert set(source.domain.vertices) <= {a.center for a in source.atoms}
    assert [a.source_id for a in source.atoms] == list(range(len(source.atoms)))
    xs = sorted({a.center[0] for a in source.atoms})
    assert xs == [
        F(x, 256) for x in ([-64, 16, 80] if case == 'single' else [-64, -16, 16, 80])
    ]
    gap = max(b - a for a, b in pairwise(xs))
    assert (gap / 2) ** 2 + F(64, 256) ** 2 < min(
        (a.radius + source.probe) ** 2 for a in source.atoms
    )
    limits = []
    for x in xs:
        ring = [a for a in source.atoms if a.center[0] == x]
        assert len(ring) == 4
        assert {a.center[1:] for a in ring} == {
            (F(y, 256), F(z, 256)) for y in (-48, 48) for z in (-64, 64)
        }
        (radius,) = {a.radius for a in ring}
        limit = F(80, 256) - radius
        assert all(
            (a.center[0] - x) ** 2 + F(80, 256) ** 2 > (a.radius + limit) ** 2
            for a in source.atoms
            if a.center[0] != x
        )
        limits.append(256 * limit)
    assert (
        limits
        == {
            'single': [42, 40, 41],
            'tied': [42, 40, 40, 41],
            'unequal': [42, 41, 40, 41],
        }[case]
    )


@pytest.mark.parametrize(
    ('case', 'sequence'),
    [
        ('single', ['2', '2', '11', '10', '00', '00']),
        ('tied', ['2', '2', '101', '100', '00', '00']),
        ('unequal', ['2', '2', '11', '11', '100', '000', '00']),
    ],
)
def test_independent_closures_and_measured_rooms(case, sequence):
    reference = study.reference(case)
    rows = reference['sweep']
    assert [
        ''.join(str(len(r['outlets'])) for r in row['rooms']) for row in rows
    ] == sequence
    assert [F(row['probe_nm']) for row in rows] == [
        F(39, 256),
        F(nextafter(40 / 256, -inf)),
        F(40, 256),
        *([F(nextafter(41 / 256, -inf))] if case == 'unequal' else []),
        F(41, 256),
        F(42, 256),
        F(43, 256),
    ]
    for row in rows:
        probe = F(row['probe_nm'])
        assert row['rooms'][0]['cores'][0] == 'left'
        assert row['rooms'][-1]['cores'][-1] == 'right'
        if probe < F(42, 256):
            assert 'west' in row['rooms'][0]['outlets']
        if probe < F(41, 256):
            assert 'east' in row['rooms'][-1]['outlets']
    if case == 'unequal':
        assert rows[2]['rooms'][0]['cores'] == ['left', 'middle']
        assert rows[-2]['rooms'][1] == {'cores': ['middle'], 'outlets': []}
    assert len(reference['parts']) == (2 if case == 'single' else 3)
    for part in reference['parts']:
        assert part['regions'] == 1 and part['openings'] == 2
        assert (
            part['locations']['start']['opening'] != part['locations']['end']['opening']
        )
        lo, hi = map(F, part['volume_nm3'])
        assert 0 < lo <= hi and hi - lo <= F(1, 10**9)
    for portal in reference['portals']:
        lo, hi = map(F, portal['area_nm2'])
        assert 0 < lo <= hi and hi - lo <= F(1, 10**12)
