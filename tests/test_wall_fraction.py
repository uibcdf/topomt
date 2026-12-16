"""Check whole boundaries, half-open bands and rearranged square gaps."""

from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import wall_fraction as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _interval
from devtools.reference_validator.verify._interval import _exact, _Interval

ARCHIVE = '100854ea86aa5dc3333692f2ab075b85d45e0cae466967204af9720c81bb9cd7'


def test_swapping_gaps_preserves_areas_and_changes_both_middle_windows():
    saved = _read(study.prism.CASE / 'wall_fraction_v1.json.gz', ARCHIVE)
    assert saved['controls'] == study.controls()
    protocol = study.prism.CASE / 'wall_fraction_protocol.md'
    assert (
        saved['protocol_sha256']
        == study.PROTOCOL
        == sha256(protocol.read_bytes()).hexdigest()
    )
    rows = {(r['variant'], r['probe_A']): r for r in saved['profiles']}
    assert len(rows) == 13
    for radius in (0.2, 0.4, 0.55):
        left, center = (rows[k, radius] for k in study.PAIR)
        for field in ('wall_nm2', 'hull_nm2', 'volume_nm3', 'fraction'):
            assert agree(
                _interval(left['whole'][field]), _interval(center['whole'][field])
            )
        assert not left['midpoint_lateral_exit'] and center['midpoint_lateral_exit']
        for key in ('middle_3A', 'middle_6A'):
            assert (
                _interval(left[key]['fraction']).lower
                > _interval(center[key]['fraction']).upper
            )
    original = [rows[f'extension_{k}', 0.4] for k in range(8)]
    assert [r['openings'] for r in original] == [3] * 6 + [6, 2]
    for row in rows.values():
        assert {'dfnd', 'geometry'} <= {
            r['context']['method'] for r in row['scientific_attribution']['references']
        }
        for bands in row['bands'].values():
            for field in ('volume_nm3', 'wall_nm2', 'hull_nm2'):
                assert agree(
                    sum((_interval(b[field]) for b in bands), _exact(0)),
                    _interval(row['whole'][field]),
                )
            for b in bands:
                assert study.fraction(
                    _interval(b['wall_nm2']), _interval(b['hull_nm2'])
                ) == _interval(b['fraction'])


def test_bounds_respect_the_repeated_numerator_and_missing_boundary():
    assert study.fraction(_Interval(F(2), F(3)), _Interval(F(3), F(6))) == _Interval(
        F(1, 4), F(1, 2)
    )
    assert study.fraction(_exact(2), _exact(0)) == _exact(1)
    assert study.fraction(_exact(0), _exact(3)) == _exact(0)
    assert study.fraction(_exact(0), _exact(0)) is None
    with pytest.raises(ArithmeticError, match='zero'):
        study.fraction(_Interval(F(), F(1)), _exact(0))
    with pytest.raises(ValueError, match='negative'):
        study.fraction(_exact(-1), _exact(1))


def test_pooling_uses_real_areas_including_a_terminal_opening():
    rows = [
        dict(wall=_exact(1), hull=_exact(0)),
        dict(wall=_exact(0), hull=_exact(3)),
    ]
    assert _interval(study.pooled(rows)['fraction']) == _exact(F(1, 4))


def test_opening_measure_is_independent_of_registered_mouth_count():
    rows = study.controls()
    assert len(rows) == 11
    lattice = [r for r in rows if r['probe_A'] == 0.4]
    assert {r['parent'] for r in lattice} == {'PRC-1', 'CHA-1'}
    for r in lattice:
        assert r['openings'] == 49
        share = _interval(r['fraction'])
        assert F('0.68') < share.lower <= share.upper < F('0.69')
    split = [r for r in rows if r['case'] == 'blind_well_d6_r6' and r['probe_A'] == 2.2]
    assert {r['parent'] for r in split} == {'POC-1', 'POC-2'}


def test_opening_at_the_upper_cut_survives_without_a_fictitious_section():
    row = study.measure('central_gap', 40)
    saved = _read(study.prism.CASE / 'wall_fraction_v1.json.gz', ARCHIVE)
    (expected,) = (
        r
        for r in saved['profiles']
        if r['variant'] == 'central_gap' and r['probe_A'] == 0.4
    )
    for field in ('bands', 'whole', 'model_sha256'):
        assert row[field] == expected[field]
    bands = row['bands']['shifted']
    end = bands[-1]
    assert end['index'] == 5
    assert _interval(end['volume_nm3']) == _exact(0)
    assert _interval(end['hull_nm2']).lower > 0
    assert _interval(end['wall_nm2']) == _exact(0)
    assert row['midpoint_lateral_exit']
    assert row['openings'] == 3
    assert _interval(row['middle_3A']['fraction']).upper < F(3, 100)
    for grid in row['bands'].values():
        for field in ('volume_nm3', 'wall_nm2', 'hull_nm2'):
            assert agree(
                sum((_interval(b[field]) for b in grid), _exact(0)),
                _interval(row['whole'][field]),
            )
