"""Measure synchronous and buffered strict DFND on bounded crambin runs."""

import argparse
import json
import random
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from hashlib import sha256
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from tempfile import TemporaryDirectory
from time import perf_counter

import molsysmt as msm
import numpy as np

import topomt as tpm
from devtools.benchlab import protein_shared_faces as proteins
from devtools.benchlab.rust_clipping import native_clipping
from devtools.benchlab.trajectory_frames import QUERY, coordinates, frame_record
from topomt import pyunitwizard as puw

_STEPS = 24
_INTERVAL = 8
_FORCE_FIELDS = ('amber14-all.xml', 'implicit/obc2.xml')


def _atom_key(atom):
    residue = atom.residue
    return (
        residue.chain.id,
        residue.id,
        residue.insertionCode,
        atom.name,
        atom.element.symbol,
    )


def _source_atom_rows(original, hydrogenated):
    """Map the unchanged PDB atom identities into the OpenMM site order."""
    keys = [_atom_key(atom) for atom in original.atoms()]
    lookup = {_atom_key(atom): atom.index for atom in hydrogenated.atoms()}
    if len(set(keys)) != len(keys) or len(lookup) != hydrogenated.getNumAtoms():
        raise ValueError('Expected a unique source identity for each atom')
    return np.array([lookup[key] for key in keys], dtype=int)


def _simulation(app, mm, unit, topology, system):
    integrator = mm.LangevinMiddleIntegrator(
        300 * unit.kelvin, 1 / unit.picosecond, 1 * unit.femtosecond
    )
    integrator.setRandomNumberSeed(47349)
    return app.Simulation(
        topology,
        system,
        integrator,
        mm.Platform.getPlatformByName('CPU'),
        {'Threads': '1', 'DeterministicForces': 'true'},
    )


def _analyze(source, selection, step, positions):
    msm.set(
        source,
        coordinates=puw.quantity(positions[None], 'nm'),
        structure_id=[str(step)],
    )
    return tpm.get_topography(source, selection=selection, **QUERY)


class _Reporter:
    """Pass a frame's independently owned coordinates to the receiver."""

    def __init__(self, unit, source_rows, interval, receive):
        self.unit = unit
        self.source_rows = source_rows
        self.interval = interval
        self.receive = receive

    def describeNextReport(self, simulation):
        return {
            'steps': self.interval - simulation.currentStep % self.interval,
            'periodic': False,
            'include': ['positions'],
        }

    def report(self, simulation, state):
        start = perf_counter()
        step = simulation.currentStep
        time_ps = state.getTime().value_in_unit(self.unit.picosecond)
        xyz = state.getPositions(asNumpy=True).value_in_unit(self.unit.nanometer)
        self.receive(step, time_ps, xyz[self.source_rows], start)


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
        self._pending.append((step, self._executor.submit(function, *args)))
        self.high_water = max(self.high_water, len(self._pending))

    def finish(self):
        while self._pending:
            self._collect()


def _snapshot_metadata(step, time_ps, positions):
    return dict(
        step=step,
        time_ps=time_ps,
        coordinates_nm_sha256=sha256(positions.tobytes()).hexdigest(),
    )


def _synchronous(integrate, analyze):
    observed = []

    def receive(step, time_ps, positions, captured):
        topography = analyze(step, positions)
        elapsed = perf_counter() - captured
        observed.append((step, time_ps, positions, topography, elapsed))

    seconds = integrate(receive)
    frames, requested = [], []
    for step, time_ps, xyz, topography, elapsed in observed:
        metadata = _snapshot_metadata(step, time_ps, xyz)
        requested.append(metadata)
        frames.append(
            dict(**metadata, seconds=round(elapsed, 6), **frame_record(topography))
        )
    return frames, requested, dict(live_seconds=seconds, drained_seconds=seconds)


def _buffered(integrate, analyze, *, capacity, policy):
    requested = []

    def process(metadata, positions, captured):
        start = perf_counter()
        topography = analyze(metadata['step'], positions)
        end = perf_counter()
        return dict(
            **metadata,
            seconds=round(end - captured, 6),
            before_analysis_seconds=round(start - captured, 6),
            analysis_seconds=round(end - start, 6),
            **frame_record(topography),
        )

    with ThreadPoolExecutor(max_workers=1) as executor:
        queue = _AnalysisQueue(executor, capacity=capacity, policy=policy)

        def receive(step, time_ps, positions, captured):
            metadata = _snapshot_metadata(step, time_ps, positions)
            requested.append(metadata)
            queue.submit(step, process, metadata, positions, captured)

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
            skipped_steps=queue.skipped_steps,
        ),
    )


def run(
    library=None,
    workers=1,
    *,
    steps=_STEPS,
    interval=_INTERVAL,
    policy=None,
    capacity=1,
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
    with TemporaryDirectory() as directory:
        path, pdb_digest, selection, atoms = proteins._pinned_pdb('1crn', directory)
        pdb = app.PDBFile(str(path))
        source = msm.convert(str(path), to_form='molsysmt.MolSys')
    forcefield = app.ForceField(*_FORCE_FIELDS)
    modeller = app.Modeller(pdb.topology, pdb.positions)
    random_state = random.getstate()
    try:
        random.seed(265284)
        modeller.addHydrogens(
            forcefield, pH=7.0, platform=mm.Platform.getPlatformByName('CPU')
        )
    finally:
        random.setstate(random_state)
    source_rows = _source_atom_rows(pdb.topology, modeller.topology)
    if len(source_rows) != atoms:
        raise ValueError('The OpenMM mapping does not cover the pinned DFND atoms')
    initial = modeller.positions.value_in_unit(unit.nanometer)
    if not np.allclose(
        np.asarray(initial)[source_rows], coordinates(source)[0], rtol=0, atol=2e-15
    ):
        raise ValueError('The OpenMM mapping does not recover the source geometry')

    system = forcefield.createSystem(
        modeller.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds
    )
    relaxation = _simulation(app, mm, unit, modeller.topology, system)
    relaxation.context.setPositions(modeller.positions)
    relaxation.minimizeEnergy(maxIterations=25)
    positions = relaxation.context.getState(getPositions=True).getPositions()
    del relaxation

    def integrate(receive):
        simulation = _simulation(app, mm, unit, modeller.topology, system)
        simulation.context.setPositions(positions)
        simulation.context.setVelocitiesToTemperature(300 * unit.kelvin, 8456)
        simulation.reporters.append(_Reporter(unit, source_rows, interval, receive))
        start = perf_counter()
        simulation.step(steps)
        return perf_counter() - start

    baseline = {}

    def capture(step, time_ps, positions, _captured):
        baseline[step] = (time_ps, positions)

    baseline_seconds = integrate(capture)

    def analyze(step, positions):
        return _analyze(source, selection, step, positions)

    with native_clipping(library, workers=workers) if library else nullcontext():
        if policy is None:
            frames, requested, timings = _synchronous(integrate, analyze)
        else:
            frames, requested, timings = _buffered(
                integrate, analyze, capacity=capacity, policy=policy
            )
        expected_requests = [
            _snapshot_metadata(step, time_ps, xyz)
            for step, (time_ps, xyz) in baseline.items()
        ]
        if requested != expected_requests:
            raise ValueError('The baseline and live requested snapshots differ')
        for frame in frames:
            step = frame['step']
            rebuilt = frame_record(analyze(step, baseline[step][1]))
            if any(frame[k] != value for k, value in rebuilt.items()) or rebuilt[
                'context'
            ]['structure_ids'] != [str(step)]:
                raise ValueError(
                    f'Offline replay changed the live result for step {step}'
                )
    analyzed_steps = [row['step'] for row in frames]
    skipped_steps = timings.pop('skipped_steps', [])
    expected_steps = list(range(interval, steps + 1, interval))
    if (
        list(baseline) != expected_steps
        or sorted(analyzed_steps + skipped_steps) != expected_steps
    ):
        raise ValueError('An OpenMM snapshot was duplicated or had no disposition')
    duration_ns = steps * 1e-6
    live_seconds = timings.pop('live_seconds')
    drained_seconds = timings.pop('drained_seconds')
    return dict(
        input_sha256=pdb_digest,
        source_atom_count=atoms,
        particle_count=system.getNumParticles(),
        mapping_sha256=sha256(source_rows.tobytes()).hexdigest(),
        openmm_version=mm.__version__,
        force_fields=_FORCE_FIELDS,
        periodic=system.usesPeriodicBoundaryConditions(),
        timestep_fs=1,
        steps=steps,
        interval=interval,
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
                not in ('seconds', 'before_analysis_seconds', 'analysis_seconds')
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
    expected = reference['checkpoints'].get(scope)
    if expected is None:
        raise ValueError(
            f'No saved OpenMM replay for {result["steps"]} steps at interval {result["interval"]}'
        )
    if result['requested'] != expected['requested']:
        raise ValueError('OpenMM replay changed the requested snapshots')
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
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--workers', type=int, default=1)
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
    args = parser.parse_args()
    result = run(
        args.rust_library,
        args.workers,
        steps=args.steps,
        interval=args.interval,
        policy=args.policy,
        capacity=args.capacity,
    )
    if args.check:
        _check_replay(result, json.loads(args.check.read_text()))
    print(json.dumps(result, sort_keys=True))
