"""Check the two-plane arm independently of its location and volume predictions."""

from dataclasses import replace
from fractions import Fraction as F
from math import isqrt

import pytest

from devtools.benchlab import staggered_window as study
from devtools.benchlab import window_transition as original
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify.geometry import cell_is_free, segment_is_free

PREDICTIONS = study.PROTOCOL_PATH.parent / 'staggered_window_predictions_v1.json.gz'


def test_only_the_two_opposing_pairs_move_and_the_hull_survives():
    before, routes = original.holdouts()
    models, paths = study.arms()
    assert paths == routes and models.keys() == before.keys()
    for name, source in models.items():
        previous = before[name]
        assert source.domain == previous.domain and source.probe == previous.probe
        assert set(source.domain.vertices) <= {a.center for a in source.atoms}
        changes = [
            (a, b) for a, b in zip(previous.atoms, source.atoms, strict=True) if a != b
        ]
        assert len(changes) == 4
        for old, new in changes:
            assert old.source_id == new.source_id
            assert old.radius == new.radius == F(1, 8)
            assert old.center[0] == F(5, 4) and old.center[1:] == new.center[1:]
            assert new.center[0] == (F(39, 32) if old.center[1] else F(41, 32))
    assert changed_balls_clear_box(
        models['contracting'], models['reopening'], original.reference_box()
    )['certified']


def test_four_disks_determine_the_central_patch_and_axis_clearance():
    models, _ = study.arms()
    h = F(1, 4)
    c, d = F(5, 4), F(1, 32)
    expected = {(c - d, -h, 0), (c - d, h, 0), (c + d, 0, -h), (c + d, 0, h)}
    for source in models.values():
        four = [a for a in source.atoms if a.center in expected]
        assert len(four) == 4
        assert all((a.radius + source.probe) / h == F(7, 8) for a in four)
        # For m = max(|y|, |z|)/H in [1/4,1/2], the nearest cardinal
        # disk's squared lateral distance is at most (1-m)^2 + m^2.
        radius_squared = F(7, 8) ** 2 - (2 * d / h) ** 2
        assert radius_squared > F(3, 4) ** 2 + F(1, 4) ** 2
        others = replace(source, atoms=tuple(a for a in source.atoms if a not in four))
        inner = Box(point((c - d, -h / 4, -h / 4)), point((c + d, h / 4, h / 4)))
        assert cell_is_free(others, inner)
        bound = F(33, 256)
        assert (bound + F(1, 8)) ** 2 > h * h + d * d
        assert segment_is_free(
            replace(others, probe=bound), point((c - d, 0, 0)), point((c + d, 0, 0))
        )


def _sections(*areas):
    return [
        dict(
            bracket_nm=[str(i), str(i + 1)],
            possible_nm=[[str(i + F(1, 4)), str(i + F(3, 4))]],
            area_nm2=list(map(str, bounds)),
        )
        for i, bounds in enumerate(areas)
    ]


def test_directional_contraction_does_not_require_exact_positions():
    rows = _sections((7, 8), (4, 5), (1, 2))
    assert study.contraction(rows, 1) == 'supported'
    assert study.contraction(rows, 0) == study.contraction(rows, 2) == 'unresolved'
    assert study.contraction(_sections((7, 8), (3, 5), (4, 6)), 1) == 'unresolved'
    assert study.contraction(_sections((7, 8), (3, 5), (6, 7)), 1) == 'excluded'
    rows[1]['possible_nm'] = [['1', '3/2']]
    assert study.contraction(rows, 1) == 'unresolved'


def test_a_missing_interval_cannot_create_a_new_adjacency():
    rows = _sections((7, 8), (4, 5), (3, 4), (1, 2))
    with pytest.raises(ValueError, match='consecutive'):
        study.contraction([rows[0], rows[1], rows[3]], 1)


def _reference_area():
    # The arcs meet at (s,s) with s = (1 - sqrt(1/2))/2 in lattice units.
    # Bound the inverse tangent by adjacent alternating partial sums.
    scale = 10**12
    root = isqrt(scale**2 // 2)
    a = (1 - F(root + 1, scale)) / 2
    b = (1 - F(root, scale)) / 2

    def series(s, terms):
        x = s / (1 - s)
        return sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(terms))

    return (a - F(3, 4) * series(b, 9)) / 4, (b - F(3, 4) * series(a, 8)) / 4


def test_six_searches_enclose_the_independent_area_minimum_between_both_pairs():
    data = _read(PREDICTIONS, study.PREDICTION_SHA)
    assert data['protocol_sha256'] == study.PROTOCOL
    assert data['direction_nm'] == [['0', '0', '0'], ['9/4', '0', '0']]
    assert data['section_side_nm'] == '1/4'
    models, _ = study.arms()
    a, b = _reference_area()
    assert F('0.004751942090') < a < b < F('0.004751942091')
    for name, model in models.items():
        arm = data['cases'][name]
        assert arm['source_sha256'] == model.digest and arm['probe_nm'] == '3/32'
        assert set(arm['phases']) == {'0', '1/2', '1/3'}
        expected = 'supported' if name == 'contracting' else 'excluded'
        for rows in arm['phases'].values():
            assert len(rows) == 8
            assert all(
                row['contraction'] == study.contraction(rows, i)
                for i, row in enumerate(rows)
            )
            (target,) = [row for row in rows if row['position_nm'] is None]
            assert target['contraction'] == expected
            (span,) = target['possible_nm']
            left, right = map(F, span)
            assert F(39, 32) < left < F(5, 4) < right < F(41, 32)
            lo, hi = map(F, target['area_nm2'])
            assert lo <= a < b <= hi
