"""Check the two-plane arm independently of its location and volume predictions."""

from dataclasses import replace
from fractions import Fraction as F
from math import isqrt

import pytest

from devtools.benchlab import paired_apertures as paired
from devtools.benchlab import staggered_window as study
from devtools.benchlab import window_transition as original
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify.geometry import cell_is_free, segment_is_free
from topomt import pyunitwizard as puw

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


def test_a_volume_from_the_wrong_cut_fails_even_inside_the_envelope():
    values = (puw.quantity(0.04, 'nm**3'), puw.quantity(40.0, 'angstrom**3'))
    with pytest.raises(ArithmeticError, match='volume'):
        paired._checked_volume(values, ['0.048', '0.048'])


def test_an_unrelated_prediction_cannot_trigger_partition_checks(tmp_path):
    wrong = tmp_path / 'other.gz'
    wrong.write_bytes(PREDICTIONS.read_bytes() + b'x')
    with pytest.raises(ValueError, match='digest'):
        study.evaluate(wrong, 'contracting', ('python',))


def _check_overlap(*bounds):
    intervals = [tuple(map(F, pair)) for pair in bounds]
    assert all(0 < a <= b and b - a <= F(1, 10**9) for a, b in intervals)
    assert max(a for a, _ in intervals) <= min(b for _, b in intervals)


def test_four_distinct_public_extents_keep_the_mouths_in_both_arms():
    records = {
        'contracting': 'df561118d4943e223182a83a6d9b16b7a077bf405c6ff056efe7ff2098754d01',
        'reopening': '7ef7bf60ccf567b14c5e63f013d0610bf7c025b91b15550a2b7007e88686592a',
    }
    models, _ = study.arms()
    matched = []
    for name, digest in records.items():
        record = _read(
            PREDICTIONS.parent / f'staggered_window_{name}_v1.json.gz', digest
        )
        assert record['prediction_sha256'] == study.PREDICTION_SHA
        assert record['case'] == name and record['source_sha256'] == models[name].digest
        assert record['same_box']['certified'] and not record['chord_free']
        assert all(record['routes_free'].values())
        mouths = record['original_mouths']
        assert sorted(mouths.values()) == [1, 2, 3, 4]
        cuts = record['candidates']
        assert [row['east_plane_nm'] for row in cuts] == [
            '1/2',
            '39/32',
            '5/4',
            '41/32',
        ]
        assert len({row['partition_key'] for row in cuts}) == 4
        public = record['public_chamber']
        assert (
            [r['backend'] for r in public] == record['backends'] == ['python', 'rust']
        )
        for result in public:
            assert (
                result['feature_id'] == 'CHA-1'
                and result['extent_status'] == 'multiple_extents'
            )
            assert len(result['cut_intervals_nm3']) == 4
            for key, field in (
                ('common', 'common'),
                ('possible', 'possible'),
                ('disputed', 'variable'),
            ):
                _check_overlap(
                    result['volume_intervals_nm3'][key],
                    record['envelope'][f'{field}_volume_nm3'],
                )
        for cut in cuts:
            assert cut['checked_topology']['surviving_components'] == 5
            assert cut['checked_topology']['blocked'] == 4
            assert sorted(cut['part_openings']) == [[], [1], [2], [3], [4]]
            _check_overlap(
                cut['reference_volume_nm3'],
                cut['native_volume_nm3'],
                *(entry['cut_intervals_nm3'][cut['east_plane_nm']] for entry in public),
            )
        assert F(cuts[0]['missed_nm3'][0]) > F(15, 1000)
        assert cuts[2]['missed_nm3'] == cuts[2]['excess_nm3'] == ['0', '0']
        _check_overlap(cuts[1]['missed_nm3'], cuts[3]['excess_nm3'])
        assert F('0.00015499') < F(cuts[1]['missed_nm3'][0]) < F('0.000155')
        matched.append((mouths, public, [cut['reference_volume_nm3'] for cut in cuts]))
    assert matched[0] == matched[1]
