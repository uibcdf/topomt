"""Independent correspondence and complete receiving controls for frame studies."""

import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab import trajectory_frames as study


def test_delaunay_flip_changes_carriers_but_preserves_one_verified_track():
    result = study.flip_control()
    before, after = result['frames']
    assert before['carriers'] == [[0, 1, 3, 4], [0, 2, 3, 4], [1, 2, 3, 4]]
    assert after['carriers'] == [[0, 1, 2, 3], [0, 1, 2, 4]]
    assert before['support_key'] != after['support_key']
    for frame in (before, after):
        assert frame['reference']['reference_regions'] == 1
        assert frame['reference']['reference_openings'] == 1
    assert result['matches'][0]['exact'] is False
    assert result['matches'][0]['jaccard'] == 1.0
    assert len(set(result['track_ids'])) == 1
    assert [event['type'] for event in result['events']] == ['birth']


def test_preparing_atom_inventory_retains_current_coordinates_and_frame_context():
    entries = study.flip_systems()
    first = entries[0]
    coords = np.stack([study.coordinates(system)[0] for system in entries])
    system = study.series(first, coords)
    selection = [4, 0, 3, 1, 2]
    prepared = study.AtomInventory(system, selection)
    options = dict(
        method='dfnd',
        selection=selection,
        probe_radius=study.PROBE,
        connectivity_policy='shared_faces',
    )
    first_result = tpm.get_topography(system, structure_indices=0, **options)
    expected = tpm.get_topography(system, structure_indices=1, **options)
    with prepared.receive():
        actual = tpm.get_topography(system, structure_indices=1, **options)
    assert study.frame_record(actual) == study.frame_record(expected)
    assert study.frame_record(actual)['context']['structure_ids'] == ['11']
    assert (
        study.frame_record(actual)['context']
        != study.frame_record(first_result)['context']
    )
    assert (
        study.fingerprints(actual)['substrate_key']
        != study.fingerprints(first_result)['substrate_key']
    )
    assert prepared.selected_calls == prepared.radius_calls == 1


def test_openmm_source_rows_follow_atom_identity_across_hydrogen_insertion():
    from devtools.benchlab.openmm_frames import _source_atom_rows

    app = pytest.importorskip('openmm.app')
    original, hydrogenated = app.Topology(), app.Topology()
    residue = original.addResidue('GLY', original.addChain('A'), id='14')
    original.addAtom('C', app.element.carbon, residue)
    original.addAtom('N', app.element.nitrogen, residue)
    residue = hydrogenated.addResidue('GLY', hydrogenated.addChain('A'), id='14')
    hydrogenated.addAtom('N', app.element.nitrogen, residue)
    hydrogenated.addAtom('H', app.element.hydrogen, residue)
    hydrogenated.addAtom('C', app.element.carbon, residue)
    np.testing.assert_array_equal(_source_atom_rows(original, hydrogenated), [2, 0])


def test_openmm_queue_records_skipped_steps_and_drains_accepted_work():
    from concurrent.futures import ThreadPoolExecutor
    from threading import Event

    from devtools.benchlab.openmm_frames import _AnalysisQueue

    release = Event()

    def analyze(step):
        assert release.wait(5.0)
        return step

    with ThreadPoolExecutor(max_workers=1) as executor:
        queue = _AnalysisQueue(executor, capacity=2, policy='skip')
        try:
            queue.submit(8, analyze, 8)
            queue.submit(16, analyze, 16)
            queue.submit(24, analyze, 24)
            assert queue.skipped_steps == [24]
            assert queue.high_water == 2
        finally:
            release.set()
        queue.finish()
    assert queue.completed == {8: 8, 16: 16}


def test_openmm_queue_blocks_at_capacity_and_propagates_worker_failure():
    from concurrent.futures import Future

    from devtools.benchlab.openmm_frames import _AnalysisQueue

    calls = []

    class Deferred(Future):
        def __init__(self, function, args):
            super().__init__()
            self.function = function
            self.args = args

        def result(self, timeout=None):
            if not self.done():
                try:
                    self.set_result(self.function(*self.args))
                except ValueError as error:
                    self.set_exception(error)
            return super().result(timeout)

    class ControlledExecutor:
        def submit(self, function, *args):
            return Deferred(function, args)

    def analyze(step):
        calls.append(step)
        if step == 24:
            raise ValueError('analysis failed')
        return step

    queue = _AnalysisQueue(ControlledExecutor(), capacity=1, policy='block')
    queue.submit(8, analyze, 8)
    queue.submit(16, analyze, 16)
    assert calls == [8]
    queue.submit(24, analyze, 24)
    with pytest.raises(ValueError, match='analysis failed'):
        queue.finish()
    assert queue.skipped_steps == []
    assert queue.high_water == 1
    assert queue.completed == {8: 8, 16: 16}


def test_openmm_replay_accepts_runtime_dependent_skips_but_compares_their_input():
    from devtools.benchlab.openmm_frames import _check_replay, _checkpoint

    requested = [
        {'step': step, 'coordinates_nm_sha256': str(step)} for step in (8, 16, 24)
    ]
    reference = dict(
        input_sha256='input',
        mapping_sha256='mapping',
        steps=24,
        interval=8,
        requested=requested,
        frames=[dict(**row, result=str(row['step']), seconds=1.0) for row in requested],
    )
    frozen = {
        'checkpoints': {
            '24:8': {'checkpoint': _checkpoint(reference), 'requested': requested}
        }
    }
    observed = {**reference, 'frames': reference['frames'][::2], 'skipped_steps': [16]}
    _check_replay(observed, frozen)
    changed = {
        **observed,
        'requested': [
            requested[0],
            {**requested[1], 'coordinates_nm_sha256': 'changed'},
            requested[2],
        ],
    }
    with pytest.raises(
        ValueError, match='requested snapshots differ|changed the requested snapshots'
    ):
        _check_replay(changed, frozen)
