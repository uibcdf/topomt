"""Guard the conditional transition signal and the original spatial alternatives."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import window_transition as trial
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _nearby, _rectangle
from devtools.benchlab.elbow_evaluation import changed_balls_clear_box
from devtools.benchlab.window_transition import calibration, transition_rank
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify.geometry import (
    cell_is_free,
    contains,
    segment_is_free,
)

PREDICTIONS = 'cd3d658ad1d5e664c5590892fac87326d704705340db2afe3352aa4ba1d5131b'


def _profile(*areas: int | tuple[int, int]) -> list[dict]:
    return [
        dict(
            position_nm=str(F(i, 16)),
            area_nm2=list(map(str, (area, area) if isinstance(area, int) else area)),
            status='supported' if i == 3 else 'excluded',
        )
        for i, area in enumerate(areas)
    ]


def test_consecutive_minima_include_neighbors_excluded_by_the_volume_test():
    rows = _profile(9, 6, 8, 4, 7, 2, 5)
    previous = [dict(row) for row in rows]
    result = transition_rank(rows)
    assert rows == previous
    assert result['selected_nm'] == '3/16'
    assert result['minima_nm'] == ['1/16', '3/16', '5/16']
    rows[3]['status'] = 'unresolved'
    assert transition_rank(rows)['status'] == 'unresolved'


@pytest.mark.parametrize(
    ('areas', 'expected'),
    [
        ((9, 6, 8, 4, 7, 5, 8), 'no_supported_boundary'),
        ((9, 4, 8, 4, 7, 2, 5), 'no_supported_boundary'),
        ((9, 6, 8, (3, 4), 7, (2, 3), 5), 'unresolved'),
        ((9, 6, 8, 4, 7, 2), 'unresolved'),
        ((9, 6, 8, 4, 7, (5, 7), 6, 2, 5), 'unresolved'),
    ],
)
def test_reopening_equal_bounds_censoring_and_hidden_neighbors(areas, expected):
    result = transition_rank(_profile(*areas))
    assert result['status'] == expected
    assert result['selected_nm'] is None


def test_a_skipped_station_or_reversed_area_cannot_create_a_neighbor():
    rows = _profile(9, 6, 8, 4, 7, 2, 5)
    with pytest.raises(ValueError, match='spacing'):
        transition_rank(rows[:4] + rows[5:])
    rows[3]['area_nm2'] = ['5', '4']
    with pytest.raises(ValueError, match='area'):
        transition_rank(rows)


def test_prior_arms_keep_both_repeated_patterns_and_the_censored_competitor():
    results = calibration()
    assert results['single_window']['selected_nm'] == '1'
    for case, rivals in (
        ('repeated_window', {'1', '2'}),
        ('repeated', {'3/4', '7/4'}),
        ('widened_remote', {'3/4', '2'}),
    ):
        assert results[case]['status'] == 'ambiguous'
        assert rivals <= set(results[case]['possible_nm'])
        assert results[case]['selected_nm'] is None


def test_only_four_distal_atoms_change_and_the_reference_box_is_unaffected():
    models, paths = trial.holdouts()
    a, b = models['contracting'], models['reopening']
    assert paths['turned'][1][0] == F(9, 4)
    box = trial.reference_box()
    assert box.upper[0] == F(5, 4)
    edit = [(x, y) for x, y in zip(a.atoms, b.atoms, strict=True) if x != y]
    assert len(edit) == 4
    for before, after in edit:
        assert before.center == after.center and before.center[0] == F(3, 2)
        assert (before.radius, after.radius) == (F(9, 64), F(3, 32))
    assert changed_balls_clear_box(a, b, box)['certified']


def test_the_two_candidate_sections_have_identical_exact_disk_geometry():
    models, _ = trial.holdouts()
    sections = []
    for model in models.values():
        for x in (F(1, 2), F(5, 4)):
            sections.append(
                {
                    (
                        atom.center[1:],
                        (atom.radius + model.probe) ** 2 - (x - atom.center[0]) ** 2,
                    )
                    for atom in model.atoms
                    if abs(x - atom.center[0]) <= atom.radius + model.probe
                }
            )
    assert sections[0] and all(section == sections[0] for section in sections[1:])


def test_a_connected_free_prism_survives_in_the_disputed_slice():
    # This lower bound is independent of the station classifier and the
    # numerical volume integrator. Its interior lies beyond the first cut.
    h = F(1, 40)
    a, b = F(1, 2), F(5, 4)
    prism = Box(point((a, -h, -h)), point((b, h, h)))
    models, paths = trial.holdouts()
    assert (b - a) * (2 * h) ** 2 == F(1875, 10**6)
    assert all(contains(trial.reference_box(), p) for p in prism.vertices)
    for model in models.values():
        assert all(contains(model.domain, p) for p in prism.vertices)
        assert cell_is_free(model, prism)
        assert segment_is_free(model, paths['turned'][0], point((a, 0, 0)))


def test_a_half_step_shift_makes_the_two_nearest_area_samples_tie():
    # Supplementary control on the sampled area signal alone. The input
    # molecules and the reference window remain fixed.
    models, _ = trial.holdouts()
    x, h, half_step = F(5, 4), F(1, 8), trial.STEP / 2
    for model in models.values():
        sides = [_rectangle(0, x + delta, h, h) for delta in (-half_step, half_step)]
        left, right = [_nearby(model, side, model.probe) for side in sides]
        assert left == right and left
        assert all(atom.center[0] == x for atom in left)
        a, b = [area_bounds(model, side) for side in sides]
        assert a == b
        assert area_bounds(model, _rectangle(0, x, h, h))[1] < a[0]


def test_frozen_transition_is_conditional_on_the_distal_ring():
    payload = (
        trial.PROTOCOL_PATH.parent / 'window_transition_predictions_v1.json.gz'
    ).read_bytes()
    assert sha256(payload).hexdigest() == PREDICTIONS
    data = json.loads(gzip.decompress(payload))
    assert data['protocol_sha256'] == trial.PROTOCOL
    assert data['calibration_sha256'] == trial.CALIBRATION
    assert data['calibration'] == calibration()
    models, _ = trial.holdouts()
    for name, model in models.items():
        profile = data['cases'][name]
        assert profile['source_sha256'] == model.digest
        assert profile['area_rank']['status'] == 'ambiguous'
        result = transition_rank(profile['stations'])
        assert result == profile['transition']
        by_position = {row['position_nm']: row for row in result['comparisons']}
        rival, window = by_position['1/2'], by_position['5/4']
        assert rival['area_nm2'] == window['area_nm2']
        assert rival['persistent'] == 'supported' and rival['outward'] == 'excluded'
        if name == 'contracting':
            assert window['status'] == 'supported'
            assert result['selected_nm'] == '5/4'
        else:
            assert window['outward'] == 'excluded'
            assert result['status'] == 'ambiguous'
            assert result['selected_nm'] is None


def test_verification_rejects_altered_predictions_before_capturing_a_graph(tmp_path):
    models, _ = trial.holdouts()
    name = 'contracting'
    profile = dict(
        source_sha256=models[name].digest,
        stations=_profile(9, 6, 8, 4, 7, 2, 5),
        transition=dict(selected_nm='1/2'),
    )
    frozen = dict(
        protocol_sha256=trial.PROTOCOL,
        calibration_sha256=trial.CALIBRATION,
        cases={name: profile},
    )
    path = tmp_path / 'changed.json.gz'
    path.write_bytes(gzip.compress(json.dumps(frozen).encode()))
    with pytest.raises(ValueError, match='ranking'):
        trial.evaluate(path, name, ('python',))


def test_the_checked_cuts_preserve_both_extents_on_the_same_four_arm_channel():
    receipts = {
        'contracting': '069205c48cdbbc27f54b1c83d748c4630e06b687f5f71427bd080f6d37132071',
        'reopening': '1427f81278ea354c8fdd6d1ebdda4bf1b4f38a9458c47b8165ed96c1984847e8',
    }
    checked = []
    for case, digest in receipts.items():
        archive = trial.PROTOCOL_PATH.parent / f'window_transition_{case}_v1.json.gz'
        payload = archive.read_bytes()
        assert sha256(payload).hexdigest() == digest
        data = json.loads(gzip.decompress(payload))
        assert data['case'] == case and data['prediction_sha256'] == PREDICTIONS
        assert data['meets_case_criterion'] and data['same_box']['certified']
        assert all(data['routes_free'].values()) and not data['chord_free']
        assert data['backends'] == ['python', 'rust']
        first, last = data['candidates']
        assert [first['east_plane_nm'], last['east_plane_nm']] == ['1/2', '5/4']
        assert first['part_openings'] == last['part_openings']
        assert sorted(part[0] for part in first['part_openings'] if part) == [
            1,
            2,
            3,
            4,
        ]
        for cut in (first, last):
            assert cut['checked_topology']['surviving_components'] == 5
            assert cut['checked_topology']['blocked'] == 4
            assert cut['volume_certificate_sha256']
        assert F(first['missed_nm3'][0]) > F(15, 1000)
        assert last['missed_nm3'] == last['excess_nm3'] == ['0', '0']
        expected = {
            'common': first['reference_volume_nm3'],
            'possible': last['reference_volume_nm3'],
            'disputed': first['missed_nm3'],
        }
        public = data['public_chamber']
        assert [p['backend'] for p in public] == data['backends']
        for result in public:
            assert result['extent_status'] == 'multiple_extents'
            assert result['feature_id'] == 'CHA-1'
            for quantity, reference in expected.items():
                low, high = map(F, result['volume_intervals_nm3'][quantity])
                a, b = map(F, reference)
                assert max(low, a) <= min(high, b)
                assert max(high - low, b - a) <= F(1, 10**9)
        assert public[0]['volume_intervals_nm3'] == public[1]['volume_intervals_nm3']
        checked.append((data['original_mouths'], expected, public))
    assert checked[0] == checked[1]
