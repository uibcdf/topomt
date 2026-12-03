"""Measure a synchronous strict DFND reporter on a bounded crambin run."""

import argparse
import json
import random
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
    """Request positions only and optionally construct Topography synchronously."""

    def __init__(self, unit, source_rows, analyze=None):
        self.unit = unit
        self.source_rows = source_rows
        self.analyze = analyze
        self.snapshots = []

    def describeNextReport(self, simulation):
        return {
            'steps': _INTERVAL - simulation.currentStep % _INTERVAL,
            'periodic': False,
            'include': ['positions'],
        }

    def report(self, simulation, state):
        start = perf_counter()
        step = simulation.currentStep
        time_ps = state.getTime().value_in_unit(self.unit.picosecond)
        xyz = state.getPositions(asNumpy=True).value_in_unit(self.unit.nanometer)
        positions = xyz[self.source_rows]
        result = self.analyze(step, positions) if self.analyze else None
        seconds = perf_counter() - start
        self.snapshots.append((step, time_ps, positions, result, seconds))


def run(library=None, workers=1):
    """Check synchronous results against the same saved molecular snapshots."""
    import openmm as mm
    from openmm import app, unit

    if workers < 1 or (workers > 1 and library is None):
        raise ValueError('Choose a native library to run DFND with multiple workers')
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

    def integrate(reporter):
        simulation = _simulation(app, mm, unit, modeller.topology, system)
        simulation.context.setPositions(positions)
        simulation.context.setVelocitiesToTemperature(300 * unit.kelvin, 8456)
        simulation.reporters.append(reporter)
        start = perf_counter()
        simulation.step(_STEPS)
        return perf_counter() - start

    baseline = _Reporter(unit, source_rows)
    baseline_seconds = integrate(baseline)
    reporter = _Reporter(
        unit, source_rows, lambda step, xyz: _analyze(source, selection, step, xyz)
    )
    with native_clipping(library, workers=workers) if library else nullcontext():
        live_seconds = integrate(reporter)
        actual = []
        for original, observed in zip(
            baseline.snapshots, reporter.snapshots, strict=True
        ):
            step, time_ps, xyz, topo, seconds = observed
            if (step, time_ps) != original[:2] or not np.array_equal(xyz, original[2]):
                raise ValueError(
                    f'The baseline and live runs differ at OpenMM step {step}'
                )
            live_record = frame_record(topo)
            rebuilt = frame_record(_analyze(source, selection, step, xyz))
            if live_record != rebuilt or live_record['context']['structure_ids'] != [
                str(step)
            ]:
                raise ValueError(
                    f'Offline replay changed the live result for step {step}'
                )
            actual.append(
                dict(
                    step=step,
                    time_ps=time_ps,
                    coordinates_nm_sha256=sha256(xyz.tobytes()).hexdigest(),
                    seconds=round(seconds, 6),
                    **live_record,
                )
            )
    if [row['step'] for row in actual] != list(range(_INTERVAL, _STEPS + 1, _INTERVAL)):
        raise ValueError('A requested OpenMM snapshot was missed')
    return dict(
        input_sha256=pdb_digest,
        source_atom_count=atoms,
        particle_count=system.getNumParticles(),
        mapping_sha256=sha256(source_rows.tobytes()).hexdigest(),
        openmm_version=mm.__version__,
        force_fields=_FORCE_FIELDS,
        periodic=system.usesPeriodicBoundaryConditions(),
        timestep_fs=1,
        steps=_STEPS,
        interval=_INTERVAL,
        engine='rust' if library else 'python',
        workers=workers,
        baseline_seconds=round(baseline_seconds, 6),
        live_seconds=round(live_seconds, 6),
        no_analysis_ns_per_day=round((_STEPS * 1e-6) * 86400 / baseline_seconds, 6),
        live_ns_per_day=round((_STEPS * 1e-6) * 86400 / live_seconds, 6),
        peak_rss_kib=getrusage(RUSAGE_SELF).ru_maxrss,
        frames=actual,
    )


def _checkpoint(run_record):
    """Select invariant inputs and per-frame evidence, independent of timings."""
    return {
        'input_sha256': run_record['input_sha256'],
        'mapping_sha256': run_record['mapping_sha256'],
        'frames': [
            {name: value for name, value in frame.items() if name != 'seconds'}
            for frame in run_record['frames']
        ],
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rust-library', type=Path)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument(
        '--check', type=Path, help='check the saved snapshot and result fingerprints'
    )
    args = parser.parse_args()
    result = run(args.rust_library, args.workers)
    if args.check:
        reference = json.loads(args.check.read_text())
        if _checkpoint(result) != reference['checkpoint']:
            raise ValueError('OpenMM replay differed from the saved result')
    print(json.dumps(result, sort_keys=True))
