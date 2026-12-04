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


def test_openmm_source_rows_preserve_original_indices_after_excluding_water():
    from devtools.benchlab.openmm_frames import _source_atom_rows

    app = pytest.importorskip('openmm.app')
    original, prepared = app.Topology(), app.Topology()
    chain = original.addChain('A')
    residue = original.addResidue('GLY', chain, id='14')
    original.addAtom('C', app.element.carbon, residue)
    water = original.addResidue('HOH', chain, id='15')
    original.addAtom('O', app.element.oxygen, water)
    residue = original.addResidue('GLY', chain, id='16')
    original.addAtom('N', app.element.nitrogen, residue)
    chain = prepared.addChain('A')
    residue = prepared.addResidue('GLY', chain, id='14')
    prepared.addAtom('C', app.element.carbon, residue)
    prepared.addAtom('H', app.element.hydrogen, residue)
    residue = prepared.addResidue('GLY', chain, id='16')
    prepared.addAtom('N', app.element.nitrogen, residue)
    np.testing.assert_array_equal(
        _source_atom_rows(original, prepared, source_indices=[2, 0]), [2, 0]
    )


def test_periodic_image_certificate_excludes_exact_contact_and_skew():
    from fractions import Fraction

    from devtools.benchlab.openmm_frames import _isolated_image_margin

    xyz = np.array([[0.0, 1.0, 1.0], [3.5, 1.0, 1.0]])
    box = np.diag([4.0, 4.0, 4.0])
    assert _isolated_image_margin(xyz, box, Fraction(1, 4)) == Fraction(1, 4)
    increment = Fraction(1, 2**90)
    assert _isolated_image_margin(xyz, box, Fraction(1, 2) - increment) == increment
    assert _isolated_image_margin(xyz + (4, -8, 12), box, Fraction(1, 4)) == Fraction(
        1, 4
    )
    with pytest.raises(ValueError, match='reach the finite hull'):
        _isolated_image_margin(xyz, box, Fraction(1, 2))
    with pytest.raises(ValueError, match='orthorhombic'):
        _isolated_image_margin(
            xyz, box + [[0, 0, 0], [0.1, 0, 0], [0, 0, 0]], Fraction(1, 4)
        )


def test_openmm_images_a_bonded_selection_by_one_lattice_translation():
    from devtools.benchlab.openmm_frames import _periodic_start, _whole_image_shift

    mm = pytest.importorskip('openmm')
    unit = pytest.importorskip('openmm.unit')
    system = mm.System()
    bonds = mm.HarmonicBondForce()
    for _ in range(2):
        system.addParticle(12)
    bonds.addBond(0, 1, 0.5, 100.0)
    system.addForce(bonds)
    force = mm.NonbondedForce()
    force.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
    for _ in range(2):
        force.addParticle(0, 0.1, 0.0)
    system.addForce(force)
    system.setDefaultPeriodicBoxVectors(
        mm.Vec3(4, 0, 0), mm.Vec3(0, 4, 0), mm.Vec3(0, 0, 4)
    )
    integrator = mm.VerletIntegrator(0.001)
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName('Reference'))
    nm = unit.nanometer
    original = np.array([[3.875, 1, 1], [4.375, 1, 1]])
    context.setPositions(original * nm)
    state = context.getState(positions=True, enforcePeriodicBox=True)
    box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(nm)
    imaged = state.getPositions(asNumpy=True).value_in_unit(nm)
    assert context.getMolecules() == ((0, 1),)
    np.testing.assert_array_equal(imaged[:, 0], [-0.125, 0.375])
    np.testing.assert_array_equal(_whole_image_shift(original, imaged, box), [-1, 0, 0])
    imaged[1, 0] += 4.0
    with pytest.raises(ValueError, match='one lattice translation'):
        _whole_image_shift(original, imaged, box)
    context.setPositions((original - [4.5, 0, 0]) * nm)
    _, control = _periodic_start(context, unit, np.array([0, 1]))
    assert control == {'protein_particles': 2, 'shift': [-1, 0, 0]}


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


def test_synchronous_openmm_receiving_releases_topography_between_frames(monkeypatch):
    from time import perf_counter
    from weakref import ref

    from devtools.benchlab import openmm_frames

    class Frame:
        def __init__(self, step):
            self.step = step

    references = []

    def analyze(step, _xyz, _periodic_info):
        frame = Frame(step)
        references.append(ref(frame))
        return frame

    def integrate(receive):
        for step in (8, 16, 24):
            assert not any(reference() for reference in references)
            receive(step, step * 0.001, np.zeros((2, 3)), perf_counter(), None)
        return 1.0

    monkeypatch.setattr(
        openmm_frames, '_result_record', lambda frame, _: {'marker': frame.step}
    )
    observed, _, _ = openmm_frames._synchronous(integrate, analyze)
    assert [frame['marker'] for frame in observed] == [8, 16, 24]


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
    assert queue.blocked_steps == [16, 24]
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


def test_periodic_openmm_replay_rejects_a_changed_original_atom_map():
    from devtools.benchlab.openmm_frames import _check_replay, _checkpoint

    result = dict(
        case='2lyz',
        periodic=True,
        steps=128,
        interval=128,
        input_sha256='input',
        mapping_sha256='prepared-rows',
        requested=[{'step': 128}],
        frames=[{'step': 128, 'result': 'fingerprint'}],
        source_atom_mapping=[[1, 3], [2, 4]],
    )
    expected = {
        'checkpoints': {
            '2lyz:periodic:128:128': {
                'checkpoint': _checkpoint(result),
                'requested': result['requested'],
                'source_atom_mapping': result['source_atom_mapping'],
            }
        }
    }
    _check_replay(result, expected)
    changed = {**result, 'source_atom_mapping': [[0, 3], [2, 4]]}
    with pytest.raises(ValueError, match='changed the source atom mapping'):
        _check_replay(changed, expected)


def test_buffered_openmm_service_time_includes_fingerprinting(monkeypatch):
    from devtools.benchlab import openmm_frames

    clock = 2.0
    monkeypatch.setattr(openmm_frames, 'perf_counter', lambda: clock)

    class InlineExecutor:
        def __init__(self, max_workers):
            assert max_workers == 1

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def submit(self, function, *args):
            from concurrent.futures import Future

            future = Future()
            future.set_result(function(*args))
            return future

    def analyze(step, *_):
        nonlocal clock
        clock = 5.0
        return step

    def fingerprint(step, _):
        nonlocal clock
        clock = 6.0
        return {'id': step}

    monkeypatch.setattr(openmm_frames, 'ThreadPoolExecutor', InlineExecutor)
    monkeypatch.setattr(openmm_frames, '_result_record', fingerprint)

    def integrate(receive):
        receive(8, 0.008, np.zeros((2, 3)), 1.0, None)
        return 7.0

    frames, requested, timings = openmm_frames._buffered(
        integrate, analyze, capacity=2, policy='block'
    )
    assert frames[0]['seconds'] == 4.0
    assert frames[0]['analysis_seconds'] == 3.0
    assert frames[0]['service_seconds'] == 4.0
    assert timings['blocked_steps'] == []
    assert timings['live_seconds'] == 7.0
    record = dict(frames=frames, input_sha256='input', mapping_sha256='map')
    assert openmm_frames._checkpoint(record)['frames'] == [{**requested[0], 'id': 8}]


def test_openmm_snapshot_archive_preserves_coordinates_and_rejects_corruption(tmp_path):
    from devtools.benchlab import openmm_frames

    path = tmp_path / 'snapshots.npz'
    coordinates = np.arange(9, dtype=float).reshape(3, 3)
    periodic_info = {
        'box_nm': np.diag([4.0, 4.0, 4.0]).tolist(),
        'isolated_image_margin_nm': 0.25,
    }
    baseline = {8: (0.008, coordinates, periodic_info)}
    record = dict(periodic=True, source_atom_count=3, steps=8, interval=8)
    digest = openmm_frames._write_snapshot_archive(path, record, baseline)
    received, snapshots, received_digest = openmm_frames._read_snapshot_archive(path)
    time_ps, positions, periodic = snapshots[8]
    assert digest == received_digest
    assert {key: received[key] for key in record} == record
    assert positions.tobytes() == coordinates.tobytes()
    assert time_ps == 0.008
    assert periodic == periodic_info
    with pytest.raises(FileExistsError):
        openmm_frames._write_snapshot_archive(path, record, baseline)

    with np.load(path, allow_pickle=False) as archive:
        metadata = archive['metadata']
    np.savez_compressed(path, metadata=metadata, positions_nm=coordinates[None] + 1)
    with pytest.raises(ValueError, match='Snapshot coordinate digest'):
        openmm_frames._read_snapshot_archive(path)


def test_openmm_staged_replay_requires_the_bound_archive_and_all_step_dispositions():
    from devtools.benchlab.openmm_frames import _staged_frames

    requested = [
        {'step': step, 'coordinates_nm_sha256': str(step)} for step in (8, 16, 24)
    ]
    identity = {'case': '2lyz', 'source_atom_mapping': [[1, 3], [2, 4]]}
    archive = dict(identity, requested=requested, schema=1)
    live = dict(
        identity,
        requested=requested,
        frames=[dict(requested[0], result='fingerprint'), requested[2]],
        skipped_steps=[16],
        snapshot_sha256='archive-digest',
    )
    assert _staged_frames(archive, 'archive-digest', live) == live['frames']
    with pytest.raises(ValueError, match='archive digest'):
        _staged_frames(archive, 'other-digest', live)
    with pytest.raises(ValueError, match='disposition'):
        _staged_frames(archive, 'archive-digest', {**live, 'skipped_steps': []})
    changed = {
        **live,
        'frames': [{**requested[0], 'coordinates_nm_sha256': 'bad'}, requested[2]],
    }
    with pytest.raises(ValueError, match='snapshot metadata'):
        _staged_frames(archive, 'archive-digest', changed)
