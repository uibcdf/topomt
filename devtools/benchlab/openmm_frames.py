"""Measure synchronous and buffered strict DFND on bounded protein runs."""

import argparse
import json
import random
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from tempfile import TemporaryDirectory
from time import perf_counter

import molsysmt as msm
import numpy as np

import topomt as tpm
from devtools.benchlab import protein_shared_faces as proteins
from devtools.benchlab.rust_clipping import native_clipping
from devtools.benchlab.trajectory_frames import (
    QUERY,
    AtomInventory,
    coordinates,
    frame_record,
)
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery

_STEPS = 24
_INTERVAL = 8
_FORCE_FIELDS = ('amber14-all.xml', 'implicit/obc2.xml')
_PERIODIC_FORCE_FIELDS = ('amber14-all.xml', 'amber14/tip3p.xml')
_BOX_EDGE_NM = {'1crn': 4.4, '2lyz': 6.0}
_PME_CUTOFF_NM = 0.9
_SEEDS = {'hydrogenation': 265284, 'integrator': 47349, 'initial_velocities': 8456}


def _atom_key(atom):
    residue = atom.residue
    return (
        residue.chain.id,
        residue.id,
        residue.insertionCode,
        atom.name,
        atom.element.symbol,
    )


def _source_atom_rows(original, hydrogenated, *, source_indices=None):
    """Map selected original PDB atom identities into the prepared OpenMM order."""
    keys = [_atom_key(atom) for atom in original.atoms()]
    if source_indices is not None:
        keys = [keys[i] for i in source_indices]
    lookup = {_atom_key(atom): atom.index for atom in hydrogenated.atoms()}
    if len(set(keys)) != len(keys) or len(lookup) != hydrogenated.getNumAtoms():
        raise ValueError('Expected a unique source identity for each atom')
    return np.array([lookup[key] for key in keys], dtype=int)


def _simulation(app, mm, unit, topology, system):
    integrator = mm.LangevinMiddleIntegrator(
        300 * unit.kelvin, 1 / unit.picosecond, 1 * unit.femtosecond
    )
    integrator.setRandomNumberSeed(_SEEDS['integrator'])
    return app.Simulation(
        topology,
        system,
        integrator,
        mm.Platform.getPlatformByName('CPU'),
        {'Threads': '1', 'DeterministicForces': 'true'},
    )


def _orthorhombic_lengths(box):
    if box.shape != (3, 3):
        raise ValueError('The periodic pilot requires a positive orthorhombic box')
    lengths = np.diag(box)
    if (
        not np.isfinite(lengths).all()
        or np.any(lengths <= 0)
        or not np.array_equal(box, np.diag(lengths))
    ):
        raise ValueError('The periodic pilot requires a positive orthorhombic box')
    return lengths


def _isolated_image_margin(positions, box, max_expanded_radius):
    """Certify a positive margin from every translated atom ball to the hull."""
    lengths = _orthorhombic_lengths(box)
    lower, upper = positions.min(axis=0), positions.max(axis=0)
    # At least one lattice coordinate is nonzero. On that axis a translated
    # center is at least L - (max - min) from the protein's bounding box.
    gap = (
        min(
            Fraction(float(length)) - Fraction(float(hi)) + Fraction(float(lo))
            for length, lo, hi in zip(lengths, lower, upper, strict=True)
        )
        - max_expanded_radius
    )
    if gap <= 0:
        raise ValueError(
            'The geometric bound allows a protein image to reach the finite hull'
        )
    return gap


def _whole_image_shift(original, imaged, box):
    """Verify that all selected sites followed one lattice translation."""
    lengths = _orthorhombic_lengths(box)
    shift = np.rint((imaged[0] - original[0]) / lengths).astype(int)
    if not np.allclose(imaged, original + shift * lengths, rtol=0.0, atol=1e-12):
        raise ValueError(
            'The selected coordinates did not follow one lattice translation'
        )
    return shift


def _periodic_start(context, unit, source_rows):
    """Force and verify a translated starting image outside the primary box."""
    selected = set(source_rows)
    molecule = next(
        (group for group in context.getMolecules() if selected <= set(group)), None
    )
    if molecule is None:
        raise ValueError(
            'The periodic pilot selection must belong to one simulation molecule'
        )
    nm = unit.nanometer
    state = context.getState(positions=True)
    box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(nm)
    original = state.getPositions(asNumpy=True).value_in_unit(nm)
    for _ in range(2):
        original = original + box[0]
        positions = original * nm
        context.setPositions(positions)
        imaged = context.getState(positions=True, enforcePeriodicBox=True)
        imaged = imaged.getPositions(asNumpy=True).value_in_unit(nm)
        shift = _whole_image_shift(original[source_rows], imaged[source_rows], box)
        if np.any(shift):
            return positions, dict(
                protein_particles=len(molecule), shift=shift.tolist()
            )
        # The first displacement can move a starting image into the primary box.
    raise ValueError('The periodic start did not exercise an image change')


def _analyze(source, selection, step, positions, periodic_info=None):
    periodic_box = (
        {'box': puw.quantity(np.array([periodic_info['box_nm']]), 'nm')}
        if periodic_info is not None
        else {}
    )
    msm.set(
        source,
        coordinates=puw.quantity(positions[None], 'nm'),
        structure_id=[str(step)],
        **periodic_box,
    )
    return tpm.get_topography(source, selection=selection, **QUERY)


class _Reporter:
    """Pass a frame's independently owned coordinates to the receiver."""

    def __init__(
        self, unit, source_rows, interval, receive, *, max_expanded_radius=None
    ):
        self.unit = unit
        self.source_rows = source_rows
        self.interval = interval
        self.receive = receive
        self.max_expanded_radius = max_expanded_radius

    def describeNextReport(self, simulation):
        return {
            'steps': self.interval - simulation.currentStep % self.interval,
            'periodic': self.max_expanded_radius is not None,
            'include': ['positions'],
        }

    def report(self, simulation, state):
        start = perf_counter()
        step = simulation.currentStep
        time_ps = state.getTime().value_in_unit(self.unit.picosecond)
        xyz = state.getPositions(asNumpy=True).value_in_unit(self.unit.nanometer)
        positions = xyz[self.source_rows]
        periodic_info = None
        if self.max_expanded_radius is not None:
            box = state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(
                self.unit.nanometer
            )
            margin = _isolated_image_margin(positions, box, self.max_expanded_radius)
            periodic_info = dict(
                box_nm=box.tolist(), isolated_image_margin_nm=float(margin)
            )
        self.receive(step, time_ps, positions, start, periodic_info)


class _AnalysisQueue:
    """Cap the total number of accepted but unconsumed jobs, including the active job."""

    def __init__(self, executor, *, capacity, policy):
        if capacity < 1 or policy not in ('block', 'skip'):
            raise ValueError(
                'Choose a positive queue capacity and a block or skip policy'
            )
        self._executor = executor
        self._capacity = capacity
        self._policy = policy
        self._pending = deque()
        self.completed = {}
        self.skipped_steps = []
        self.blocked_steps = []
        self.high_water = 0
        self.blocked_seconds = 0.0

    def _collect(self):
        step, future = self._pending.popleft()
        self.completed[step] = future.result()

    def submit(self, step, function, *args):
        while self._pending and self._pending[0][1].done():
            self._collect()
        if len(self._pending) == self._capacity:
            if self._policy == 'skip':
                self.skipped_steps.append(step)
                return
            start = perf_counter()
            self._collect()
            self.blocked_seconds += perf_counter() - start
            self.blocked_steps.append(step)
        self._pending.append((step, self._executor.submit(function, *args)))
        self.high_water = max(self.high_water, len(self._pending))

    def finish(self):
        while self._pending:
            self._collect()


def _snapshot_metadata(step, time_ps, positions, periodic_info):
    return dict(
        step=step,
        time_ps=time_ps,
        coordinates_nm_sha256=sha256(positions.tobytes()).hexdigest(),
        **(periodic_info or {}),
    )


def _snapshot_requests(snapshots):
    return [
        _snapshot_metadata(step, time_ps, xyz, periodic_info)
        for step, (time_ps, xyz, periodic_info) in snapshots.items()
    ]


def _pinned_source(case, directory):
    path, digest, selection, atoms = proteins._pinned_pdb(case, directory)
    source = msm.convert(str(path), to_form='molsysmt.MolSys')
    return path, source, digest, selection, atoms


def _expanded_radius(inventory):
    radii = puw.get_value(inventory.radii, to_unit='nm')
    probe = DFNDQuery(probe_radius=QUERY['probe_radius']).probe_radius
    return Fraction(float(np.max(radii))) + Fraction(probe)


def _write_snapshot_archive(path, record, snapshots):
    metadata = dict(record, schema=1, requested=_snapshot_requests(snapshots))
    positions = np.stack([xyz for _, xyz, _ in snapshots.values()])
    buffer = BytesIO()
    np.savez_compressed(
        buffer, metadata=np.array(json.dumps(metadata)), positions_nm=positions
    )
    payload = buffer.getbuffer()
    output = path.open('xb')
    try:
        with output:
            output.write(payload)
    except BaseException:
        path.unlink(missing_ok=True)
        raise
    return sha256(payload).hexdigest()


def _read_snapshot_archive(path):
    payload = path.read_bytes()
    with np.load(BytesIO(payload), allow_pickle=False) as archive:
        metadata = json.loads(archive['metadata'].item())
        positions = archive['positions_nm']
    if metadata['schema'] != 1:
        raise ValueError('Unsupported OpenMM snapshot archive schema')
    steps = list(
        range(metadata['interval'], metadata['steps'] + 1, metadata['interval'])
    )
    requested = metadata['requested']
    if [frame['step'] for frame in requested] != steps:
        raise ValueError('OpenMM snapshot steps differ from the archived cadence')
    if (
        positions.dtype != np.float64
        or positions.shape != (len(steps), metadata['source_atom_count'], 3)
        or not np.isfinite(positions).all()
    ):
        raise ValueError('Invalid OpenMM snapshot coordinate array')
    snapshots = {}
    for frame, xyz in zip(requested, positions, strict=True):
        step, time_ps = frame['step'], frame['time_ps']
        periodic_info = None
        if metadata['periodic']:
            box = frame['box_nm']
            margin = frame['isolated_image_margin_nm']
            _orthorhombic_lengths(np.asarray(box))
            if not np.isfinite(margin) or margin <= 0:
                raise ValueError(
                    'Invalid periodic image certificate in snapshot archive'
                )
            periodic_info = dict(box_nm=box, isolated_image_margin_nm=margin)
        if frame != _snapshot_metadata(step, time_ps, xyz, periodic_info):
            raise ValueError(f'Snapshot coordinate digest differed at step {step}')
        snapshots[step] = (time_ps, xyz, periodic_info)
    return metadata, snapshots, sha256(payload).hexdigest()


def _result_record(topography, periodic_info):
    result = frame_record(topography)
    if periodic_info is not None:
        system = topography.input_context.recover_molecular_system()
        box = puw.get_value(msm.get(system, box=True), to_unit='nm')
        if not np.array_equal(box, [periodic_info['box_nm']]):
            raise ValueError('The recovered input context lost the periodic box')
    return result


def _synchronous(integrate, analyze):
    frames, requested = [], []

    def receive(step, time_ps, positions, captured, periodic_info):
        topography = analyze(step, positions, periodic_info)
        elapsed = perf_counter() - captured
        metadata = _snapshot_metadata(step, time_ps, positions, periodic_info)
        requested.append(metadata)
        frames.append(
            dict(
                **metadata,
                seconds=round(elapsed, 6),
                **_result_record(topography, periodic_info),
            )
        )

    seconds = integrate(receive)
    return frames, requested, dict(live_seconds=seconds, drained_seconds=seconds)


def _buffered(integrate, analyze, *, capacity, policy):
    requested = []

    def process(metadata, positions, captured, periodic_info):
        start = perf_counter()
        topography = analyze(metadata['step'], positions, periodic_info)
        end = perf_counter()
        result = _result_record(topography, periodic_info)
        service_seconds = perf_counter() - start
        return dict(
            **metadata,
            seconds=round(end - captured, 6),
            before_analysis_seconds=round(start - captured, 6),
            analysis_seconds=round(end - start, 6),
            service_seconds=round(service_seconds, 6),
            **result,
        )

    with ThreadPoolExecutor(max_workers=1) as executor:
        queue = _AnalysisQueue(executor, capacity=capacity, policy=policy)

        def receive(step, time_ps, positions, captured, periodic_info):
            metadata = _snapshot_metadata(step, time_ps, positions, periodic_info)
            requested.append(metadata)
            queue.submit(step, process, metadata, positions, captured, periodic_info)

        live_seconds = integrate(receive)
        start = perf_counter()
        queue.finish()
        drain_seconds = perf_counter() - start

    return (
        list(queue.completed.values()),
        requested,
        dict(
            live_seconds=live_seconds,
            drained_seconds=live_seconds + drain_seconds,
            drain_seconds=round(drain_seconds, 6),
            queue_capacity=capacity,
            queue_high_water=queue.high_water,
            blocked_seconds=round(queue.blocked_seconds, 6),
            blocked_steps=queue.blocked_steps,
            skipped_steps=queue.skipped_steps,
        ),
    )


def run(
    library=None,
    workers=1,
    *,
    case='1crn',
    steps=_STEPS,
    interval=_INTERVAL,
    policy=None,
    capacity=1,
    periodic=False,
    capture_snapshots=None,
    from_snapshots=None,
):
    """Check live results against the same saved molecular snapshots."""
    import openmm as mm
    from openmm import app, unit

    if workers < 1 or (workers > 1 and library is None):
        raise ValueError('Choose a native library to run DFND with multiple workers')
    if not 1 <= interval <= steps:
        raise ValueError(
            'Choose a positive interval with at least one requested snapshot'
        )
    if policy is not None and (policy not in ('block', 'skip') or capacity < 1):
        raise ValueError('Choose a positive queue capacity and a block or skip policy')
    if capture_snapshots is not None and from_snapshots is not None:
        raise ValueError(
            'Choose either capture or live analysis of an existing archive'
        )
    with TemporaryDirectory() as directory:
        path, source, pdb_digest, selection, atoms = _pinned_source(case, directory)
        pdb = app.PDBFile(str(path))
    original_xyz = coordinates(source)[0]
    original_pdb_xyz = np.asarray(pdb.positions.value_in_unit(unit.nanometer))
    if original_pdb_xyz.shape != original_xyz.shape or not np.allclose(
        original_pdb_xyz, original_xyz, rtol=0.0, atol=2e-15
    ):
        raise ValueError('The OpenMM and MolSysMT PDB atom inventories differ')
    inventory = AtomInventory(source, selection)
    source_indices = inventory.indices
    if len(source_indices) != atoms:
        raise ValueError('The molecular selection does not cover the pinned DFND atoms')
    force_fields = _PERIODIC_FORCE_FIELDS if periodic else _FORCE_FIELDS
    forcefield = app.ForceField(*force_fields)
    modeller = app.Modeller(pdb.topology, pdb.positions)
    if len(source_indices) != len(original_xyz):
        retained = set(source_indices)
        modeller.delete(
            atom for atom in pdb.topology.atoms() if atom.index not in retained
        )
        source = msm.extract(source, selection=source_indices)
        selection = 'all'
    random_state = random.getstate()
    try:
        random.seed(_SEEDS['hydrogenation'])
        modeller.addHydrogens(
            forcefield, pH=7.0, platform=mm.Platform.getPlatformByName('CPU')
        )
        if periodic:
            edge = _BOX_EDGE_NM[case]
            modeller.addSolvent(
                forcefield,
                model='tip3p',
                boxSize=mm.Vec3(edge, edge, edge) * unit.nanometer,
            )
    finally:
        random.setstate(random_state)
    source_rows = _source_atom_rows(
        pdb.topology, modeller.topology, source_indices=source_indices
    )
    initial = modeller.positions.value_in_unit(unit.nanometer)
    if not np.array_equal(
        coordinates(source)[0], original_xyz[source_indices]
    ) or not np.allclose(
        np.asarray(initial)[source_rows],
        original_xyz[source_indices],
        rtol=0,
        atol=2e-15,
    ):
        raise ValueError('The OpenMM mapping does not recover the source geometry')

    options = dict(nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    max_expanded_radius = None
    if periodic:
        options.update(
            nonbondedMethod=app.PME, nonbondedCutoff=_PME_CUTOFF_NM * unit.nanometer
        )
        max_expanded_radius = _expanded_radius(inventory)
    system = forcefield.createSystem(modeller.topology, **options)
    relaxation = _simulation(app, mm, unit, modeller.topology, system)
    relaxation.context.setPositions(modeller.positions)
    relaxation.minimizeEnergy(maxIterations=25)
    periodic_control = None
    if periodic:
        positions, periodic_control = _periodic_start(
            relaxation.context, unit, source_rows
        )
    else:
        positions = relaxation.context.getState(getPositions=True).getPositions()
    del relaxation

    def integrate(receive):
        simulation = _simulation(app, mm, unit, modeller.topology, system)
        simulation.context.setPositions(positions)
        simulation.context.setVelocitiesToTemperature(
            300 * unit.kelvin, _SEEDS['initial_velocities']
        )
        simulation.reporters.append(
            _Reporter(
                unit,
                source_rows,
                interval,
                receive,
                max_expanded_radius=max_expanded_radius,
            )
        )
        start = perf_counter()
        simulation.step(steps)
        return perf_counter() - start

    identity = dict(
        case=case,
        input_sha256=pdb_digest,
        source_atom_count=atoms,
        particle_count=system.getNumParticles(),
        mapping_sha256=sha256(source_rows.tobytes()).hexdigest(),
        source_atom_mapping=np.column_stack((source_indices, source_rows)).tolist(),
        openmm_version=mm.__version__,
        force_fields=list(force_fields),
        periodic=system.usesPeriodicBoundaryConditions(),
        periodic_control=periodic_control,
        nonbonded_cutoff_nm=_PME_CUTOFF_NM if periodic else None,
        seeds=_SEEDS.copy(),
        timestep_fs=1,
        steps=steps,
        interval=interval,
    )
    snapshot_sha256 = None
    if from_snapshots is None:
        baseline = {}

        def capture(step, time_ps, positions, _captured, periodic_info):
            baseline[step] = (time_ps, positions, periodic_info)

        baseline_seconds = integrate(capture)
    else:
        saved, baseline, snapshot_sha256 = _read_snapshot_archive(from_snapshots)
        differences = [
            key for key, value in identity.items() if saved.get(key) != value
        ]
        if differences:
            raise ValueError(
                f'OpenMM snapshot archive differs in {", ".join(differences)}'
            )
        baseline_seconds = saved['baseline_seconds']

    expected_steps = list(range(interval, steps + 1, interval))
    if list(baseline) != expected_steps:
        raise ValueError('The positions-only control did not report the expected steps')
    expected_requests = _snapshot_requests(baseline)
    if capture_snapshots is not None:
        record = dict(identity, baseline_seconds=round(baseline_seconds, 6))
        digest = _write_snapshot_archive(capture_snapshots, record, baseline)
        return dict(
            record,
            snapshot_sha256=digest,
            requested=expected_requests,
            peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
        )

    def analyze(step, positions, periodic_info):
        return _analyze(source, selection, step, positions, periodic_info)

    with native_clipping(library, workers=workers) if library else nullcontext():
        if policy is None:
            frames, requested, timings = _synchronous(integrate, analyze)
        else:
            frames, requested, timings = _buffered(
                integrate, analyze, capacity=capacity, policy=policy
            )
        if requested != expected_requests:
            raise ValueError('The baseline and live requested snapshots differ')
        if from_snapshots is None:
            _verify_frames(frames, baseline, analyze)
    analyzed_steps = [row['step'] for row in frames]
    skipped_steps = timings.pop('skipped_steps', [])
    if sorted(analyzed_steps + skipped_steps) != expected_steps:
        raise ValueError('An OpenMM snapshot was duplicated or had no disposition')
    duration_ns = steps * 1e-6
    live_seconds = timings.pop('live_seconds')
    drained_seconds = timings.pop('drained_seconds')
    return dict(
        identity,
        snapshot_sha256=snapshot_sha256,
        engine='rust' if library else 'python',
        workers=workers,
        policy=policy or 'synchronous',
        baseline_seconds=round(baseline_seconds, 6),
        live_seconds=round(live_seconds, 6),
        drained_seconds=round(drained_seconds, 6),
        no_analysis_ns_per_day=round(duration_ns * 86400 / baseline_seconds, 6),
        live_ns_per_day=round(duration_ns * 86400 / live_seconds, 6),
        drained_ns_per_day=round(duration_ns * 86400 / drained_seconds, 6),
        peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
        requested=requested,
        skipped_steps=skipped_steps,
        frames=frames,
        **timings,
    )


def _verify_frames(frames, snapshots, analyze):
    for frame in frames:
        step = frame['step']
        _, xyz, periodic_info = snapshots[step]
        rebuilt = _result_record(analyze(step, xyz, periodic_info), periodic_info)
        if any(frame.get(key) != value for key, value in rebuilt.items()) or rebuilt[
            'context'
        ]['structure_ids'] != [str(step)]:
            raise ValueError(f'Offline replay changed the live result for step {step}')


def _staged_frames(archive, digest, live):
    if live.get('snapshot_sha256') != digest:
        raise ValueError('The snapshot archive digest differs from the live receipt')
    differences = [
        key
        for key, value in archive.items()
        if key not in ('baseline_seconds', 'schema', 'requested')
        and live.get(key) != value
    ]
    if differences:
        raise ValueError(f'The live receipt differs in {", ".join(differences)}')
    if live['requested'] != archive['requested']:
        raise ValueError('The live receipt changed the requested snapshots')
    requests = {row['step']: row for row in archive['requested']}
    frames = live['frames']
    if sorted([row['step'] for row in frames] + live['skipped_steps']) != list(
        requests
    ):
        raise ValueError(
            'An archived OpenMM snapshot was duplicated or had no disposition'
        )
    for frame in frames:
        step = frame['step']
        if any(frame.get(key) != value for key, value in requests[step].items()):
            raise ValueError(
                f'The live frame changed the snapshot metadata for step {step}'
            )
    return frames


def verify_staged(
    snapshot_path, live_path, library=None, workers=1, *, start=None, stop=None
):
    """Verify an inclusive range of accepted live steps without running OpenMM."""
    if workers < 1 or (workers > 1 and library is None):
        raise ValueError('Choose a native library to run DFND with multiple workers')
    archive, snapshots, digest = _read_snapshot_archive(snapshot_path)
    live_bytes = live_path.read_bytes()
    frames = _staged_frames(archive, digest, json.loads(live_bytes))
    lower = min(snapshots) if start is None else start
    upper = max(snapshots) if stop is None else stop
    selected = [frame for frame in frames if lower <= frame['step'] <= upper]
    if not selected:
        raise ValueError('The selected range contains no accepted OpenMM frames')

    with TemporaryDirectory() as directory:
        _, source, pdb_digest, selection, atoms = _pinned_source(
            archive['case'], directory
        )
    inventory = AtomInventory(source, selection)
    if (
        pdb_digest != archive['input_sha256']
        or atoms != archive['source_atom_count']
        or inventory.indices.tolist()
        != [row[0] for row in archive['source_atom_mapping']]
    ):
        raise ValueError(
            'The snapshot archive differs from the pinned molecular selection'
        )
    if len(inventory.indices) != len(coordinates(source)[0]):
        source = msm.extract(source, selection=inventory.indices)
        selection = 'all'
    if archive['periodic']:
        expanded_radius = _expanded_radius(inventory)
        for _, xyz, periodic_info in snapshots.values():
            margin = _isolated_image_margin(
                xyz, np.asarray(periodic_info['box_nm']), expanded_radius
            )
            if float(margin) != periodic_info['isolated_image_margin_nm']:
                raise ValueError(
                    'The periodic snapshot image certificate did not replay'
                )

    def analyze(step, xyz, periodic_info):
        return _analyze(source, selection, step, xyz, periodic_info)

    started = perf_counter()
    with native_clipping(library, workers=workers) if library else nullcontext():
        _verify_frames(selected, snapshots, analyze)
    return dict(
        snapshot_sha256=digest,
        live_receipt_sha256=sha256(live_bytes).hexdigest(),
        verified_steps=[frame['step'] for frame in selected],
        offline_seconds=round(perf_counter() - started, 6),
        peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
        workers=workers,
    )


def _checkpoint(run_record):
    """Select invariant inputs and per-frame evidence, independent of timings."""
    return {
        'input_sha256': run_record['input_sha256'],
        'mapping_sha256': run_record['mapping_sha256'],
        'frames': [
            {
                name: value
                for name, value in frame.items()
                if name
                not in (
                    'seconds',
                    'before_analysis_seconds',
                    'analysis_seconds',
                    'service_seconds',
                )
            }
            for frame in run_record['frames']
        ],
    }


def _check_replay(result, reference):
    observed = _checkpoint(result)
    if 'checkpoints' not in reference:
        if observed != reference['checkpoint']:
            raise ValueError('OpenMM replay differed from the saved result')
        return
    scope = f'{result["steps"]}:{result["interval"]}'
    if result.get('periodic'):
        scope = f'periodic:{scope}'
    case = result.get('case', '1crn')
    if case != '1crn':
        scope = f'{case}:{scope}'
    expected = reference['checkpoints'].get(scope)
    if expected is None:
        raise ValueError(
            f'No saved OpenMM replay for {result["steps"]} steps at interval {result["interval"]}'
        )
    if result['requested'] != expected['requested']:
        raise ValueError('OpenMM replay changed the requested snapshots')
    if (
        'source_atom_mapping' in expected
        and result['source_atom_mapping'] != expected['source_atom_mapping']
    ):
        raise ValueError('OpenMM replay changed the source atom mapping')
    accepted = {frame['step'] for frame in observed['frames']}
    expected_subset = {
        **expected['checkpoint'],
        'frames': [
            frame
            for frame in expected['checkpoint']['frames']
            if frame['step'] in accepted
        ],
    }
    if observed != expected_subset:
        raise ValueError('OpenMM replay changed an analyzed snapshot')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--system', choices=proteins.CASES, default='1crn')
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument(
        '--periodic', action='store_true', help='use a cubic water box with PME'
    )
    parser.add_argument('--steps', type=int, default=_STEPS)
    parser.add_argument('--interval', type=int, default=_INTERVAL)
    parser.add_argument(
        '--policy',
        choices=('block', 'skip'),
        help='use one background consumer and block or skip the incoming frame at capacity',
    )
    parser.add_argument(
        '--capacity',
        type=int,
        default=1,
        help='maximum pending analyses, including the active frame',
    )
    parser.add_argument(
        '--check', type=Path, help='check the saved snapshot and result fingerprints'
    )
    stages = parser.add_mutually_exclusive_group()
    stages.add_argument(
        '--capture-snapshots',
        type=Path,
        help='write the positions-only control archive',
    )
    stages.add_argument(
        '--from-snapshots', type=Path, help='run live against a saved control archive'
    )
    parser.add_argument(
        '--verify-receipt',
        type=Path,
        help='verify a staged live receipt against --from-snapshots',
    )
    parser.add_argument('--start-step', type=int, help='first offline step, inclusive')
    parser.add_argument('--stop-step', type=int, help='last offline step, inclusive')
    args = parser.parse_args()
    if args.verify_receipt is not None:
        if args.from_snapshots is None or args.check is not None:
            parser.error(
                '--verify-receipt requires --from-snapshots and replaces --check'
            )
        result = verify_staged(
            args.from_snapshots,
            args.verify_receipt,
            args.rust_library,
            args.workers,
            start=args.start_step,
            stop=args.stop_step,
        )
        print(json.dumps(result, sort_keys=True))
        raise SystemExit()
    if args.start_step is not None or args.stop_step is not None:
        parser.error('--start-step and --stop-step require --verify-receipt')
    if args.capture_snapshots is not None and args.check is not None:
        parser.error('--check applies to a live run')
    result = run(
        args.rust_library,
        args.workers,
        steps=args.steps,
        interval=args.interval,
        policy=args.policy,
        capacity=args.capacity,
        periodic=args.periodic,
        case=args.system,
        capture_snapshots=args.capture_snapshots,
        from_snapshots=args.from_snapshots,
    )
    if args.check:
        _check_replay(result, json.loads(args.check.read_text()))
    print(json.dumps(result, sort_keys=True))
