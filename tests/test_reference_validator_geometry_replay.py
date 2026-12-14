"""Replay only authenticated scientific results from the archived panel."""

import json

import pytest

from devtools.dfnd import replay_validator_geometry as replay


def test_replay_uses_reference_and_rejects_changed_results(monkeypatch):
    row = replay.run('analytic_panel', 0)
    assert row['case'] == 'original/regular_tetrahedron/profile_0'
    assert row['components'] == 1 and row['precision'] == 'resolved'
    assert row['pieces'] == 24 and len(row['science']) == 64
    finish = replay.EdgeVerificationSession.finish

    def wrong(session):
        return dict(finish(session), n_components=2)

    monkeypatch.setattr(replay.EdgeVerificationSession, 'finish', wrong)
    with pytest.raises(ValueError, match='n_components'):
        replay.run('analytic_panel', 0)


def test_invalid_entry_or_digest_is_not_accepted():
    with pytest.raises(ValueError, match='index'):
        replay.run('analytic_panel', -1)
    with pytest.raises(ValueError, match='digest'):
        replay._read(b'{}', '0' * 64)
    with pytest.raises(ValueError, match='directory'):
        replay.run('island', 0)


def test_frozen_readings_cover_the_original_panel_in_order():
    root = replay.EVIDENCE / 'reference_validator_geometry_2026_12_14'
    archive = json.loads((root / 'replay.json').read_text())
    assert archive['schema'] == 'validator-geometry-replay/1'
    results = archive['results']
    for panel, count in [('analytic_panel', 44), ('larger_systems', 2)]:
        assert len(results[panel]) == count
        for index, row in enumerate(results[panel]):
            name, model, _, reference = replay._inputs(panel, index, None)
            assert row['case'] == name
            assert row['input'] == replay.record_digest(model)
            assert row['precision'] == reference['precision_status']
            assert row['components'] == reference['n_components']
            assert row['pieces'] == reference['face_piece_count']
            reference.pop('python_version')
            reference.pop('verifier_files_sha256')
            assert row['science'] == replay.record_digest(reference)
    for key in ('input', 'science', 'case'):
        assert archive['previous_well'][key] == results['larger_systems'][1][key]
    assert [row['case'] for row in results['island']] == [
        'void_with_island/1_4',
        'void_with_island/2_2',
    ]
    for row in results['island']:
        assert row['precision'] == 'not_requested'
        assert row['components'] == 1 and row['pieces'] is None
