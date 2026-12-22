"""Measure and compose first departures from finite axial entry bands."""

import argparse
import gzip
import json
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.linalg import splu

from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.pinhole_kinetics import conditional_time
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.shape_study import locate
from devtools.benchlab.square_window_reference import CASE
from devtools.benchlab.tube_diffusion_reference import (
    CASES,
    DIFFUSION,
    EVIDENCE,
    TubeCase,
    _edges,
    _positions,
    read_case,
)
from devtools.reference_validator.model import point
from topomt._ackredit import attributed, scientific_call

PROTOCOL = '2384e688a25df75535caab0d64e3e259344bc3a54d31c980c5dd4e0692500c56'
BASELINE = '918e501c1b6cacedfc870487bd9db136132e17c4035e4f9a505afb20122faffe'
SIDES = ('low', 'high')


@dataclass(frozen=True)
class Grid:
    """The reflected lattice and its multiplicity-weighted conductances."""

    resolution: int
    levels: np.ndarray
    storage: np.ndarray
    adjacency: csr_matrix
    launches: dict[str, int]

    @classmethod
    def line(cls, resolution: int) -> 'Grid':
        """A unit interval with two absorbing ends for exact checks."""
        rows = np.arange(resolution)
        adj = coo_matrix(
            (np.ones(2 * resolution), (np.r_[rows, rows + 1], np.r_[rows + 1, rows])),
            shape=(resolution + 1, resolution + 1),
        ).tocsr()
        return cls(
            resolution, np.arange(resolution + 1), np.ones(resolution + 1), adj, {}
        )


@dataclass(frozen=True)
class Departure:
    """Two-outcome first departure fields on specified launch sites."""

    sites: np.ndarray
    probability: np.ndarray
    first: np.ndarray
    second: np.ndarray
    transforms: np.ndarray | None


@dataclass(frozen=True)
class Arrival:
    """First-hit probability and conditional landing weights on one plane."""

    sites: np.ndarray
    probability: float
    weights: np.ndarray


@dataclass(frozen=True)
class Band:
    """The departure fields and the interface landing laws in a band."""

    laws: dict[int | str, Departure]
    transfers: dict[int, Arrival]


def _grid(case: TubeCase, resolution: int) -> Grid:
    mirror_axes = [k for k in range(3) if k != case.axis]
    sites = {(a.center, a.radius) for a in case.model.atoms}
    for coord, radius in sites:
        for axis in mirror_axes:
            mirror = tuple(-c if k == axis else c for k, c in enumerate(coord))
            if (mirror, radius) not in sites:
                raise ValueError(
                    'The atom model does not preserve transverse reflection'
                )
    origin, ids, coords = _positions(case, resolution, folded=True)
    a, b = _edges(case.model, ids, coords)
    orbit = np.ones(len(coords))
    for axis in mirror_axes:
        orbit[coords[:, axis] > 0] *= 2
    rates = np.maximum(orbit[a], orbit[b])
    adj = coo_matrix(
        (np.r_[rates, rates], (np.r_[a, b], np.r_[b, a])),
        shape=(len(coords), len(coords)),
    ).tocsr()
    launches = {}
    for k, p in case.starts.items():
        if any((x * resolution).denominator != 1 for x in p):
            raise ValueError('A launch must be on the sampled lattice')
        site = int(
            ids[tuple(int(x * resolution) - o for x, o in zip(p, origin, strict=True))]
        )
        if site < 0:
            raise ArithmeticError('The conserved launch point no longer fits')
        launches[k] = site
    return Grid(
        resolution,
        np.rint(coords[:, case.axis] * resolution).astype(int),
        orbit,
        adj,
        launches,
    )


def band(
    grid: Grid,
    low: int,
    high: int,
    planes: tuple[int, ...],
    *,
    points: dict[str, int] | None = None,
    spectral: bool = False,
) -> Band:
    """Stop at either adjacent plane and retain the exact discrete first-hit law."""
    interior = np.flatnonzero((grid.levels > low) & (grid.levels < high))
    faces = [np.flatnonzero(grid.levels == k) for k in (low, high)]
    incident = grid.adjacency[interior]
    full = incident.sum(axis=1).A1
    neighbors = incident[:, interior]
    faces_links = [incident[:, face] for face in faces]
    boundary = np.column_stack([m.sum(axis=1).A1 for m in faces_links])
    matrix = diags(full, format='csc') - neighbors.tocsc()
    timestep = float(1 / (DIFFUSION * grid.resolution**2))
    mass = timestep * grid.storage[interior]
    factor = scientific_call('scipy', splu, matrix)
    q = factor.solve(boundary)
    first = factor.solve(mass[:, None] * q)
    second = factor.solve(2 * mass[:, None] * first)
    if np.max(np.abs(q.sum(axis=1) - 1)) > 1e-9 or np.min(q) < -1e-10:
        raise ArithmeticError('A first-departure band lost probability')
    profiles = None
    if spectral:
        width = F(high - low, grid.resolution)
        shifts = [float(z * DIFFUSION / width**2) for z in (1, 4)]
        profiles = np.stack(
            [
                scientific_call(
                    'scipy', splu, matrix + diags(s * mass, format='csc')
                ).solve(boundary)
                for s in shifts
            ]
        )

    samples: dict[int | str, np.ndarray] = {
        k: np.flatnonzero(grid.levels[interior] == k) for k in planes
    }
    for name, site in (points or {}).items():
        i = int(np.searchsorted(interior, site))
        if i == len(interior) or interior[i] != site:
            raise ValueError('The point preparation does not lie inside the band')
        samples[name] = np.array([i])
    if not all(len(row) for row in samples.values()):
        raise ValueError('A preparation plane has no free launch sites')
    departures = {
        k: Departure(
            interior[s],
            q[s],
            first[s],
            second[s],
            profiles[:, s] if profiles is not None else None,
        )
        for k, s in samples.items()
    }

    transfers = {}
    if planes:
        launch = samples[planes[0]]
        initial = np.zeros(len(interior))
        initial[launch] = grid.storage[interior[launch]]
        initial /= initial.sum()
        visits = factor.solve(initial, trans='T')
        for k, face, links in zip((low, high), faces, faces_links, strict=True):
            flux = links.T @ visits
            p = float(flux.sum())
            if not 0 < p < 1:
                raise ArithmeticError(
                    'A registered entry direction has no transfer law'
                )
            transfers[k] = Arrival(face, p, flux / p)
        if abs(sum(t.probability for t in transfers.values()) - 1) > 1e-9:
            raise ArithmeticError('The arrival flux did not conserve mass')
    return Band(departures, transfers)


def _summary(row, weights, incoming=None):
    p, t, t2 = (weights @ v for v in (row.probability, row.first, row.second))
    conditional = t / p
    variance = t2 / p - conditional**2
    if min(p) <= 0 or min(variance) < -1e-12:
        raise ArithmeticError('Invalid conditional departure moments')
    return dict(
        exit_high=float(p[1]),
        mean_ns=float(t.sum()),
        conditional_low_ns=float(conditional[0]),
        conditional_high_ns=float(conditional[1]),
        sd_low_ns=sqrt(max(0, variance[0])),
        sd_high_ns=sqrt(max(0, variance[1])),
        joint_time_ns=t.tolist(),
        incoming_success=incoming,
        laplace=None
        if row.transforms is None
        else [
            dict(joint_low=float(x), joint_high=float(y))
            for x, y in (weights @ row.transforms)
        ],
    )


def _renewal(local, milestones, mode):
    planes = milestones[1:-1]
    state = {
        (plane, side): i
        for i, (plane, side) in enumerate((p, s) for p in planes for s in SIDES)
    }
    count = len(state)
    transitions = np.zeros((count, count + 2))
    durations = np.zeros_like(transitions)

    def targets(a, b):
        low = state[(a, 'high')] if a in planes else count
        high = state[(b, 'low')] if b in planes else count + 1
        return [low, high]

    for a, p, b in zip(milestones, planes, milestones[2:]):
        ends = targets(a, b)
        for side in SIDES:
            i = state[(p, side)]
            row = local[p]['laws']['uniform' if mode == 'uniform' else f'from_{side}']
            high = row['exit_high']
            transitions[i, ends] = [1 - high, high]
            durations[i, ends] = row['joint_time_ns']
    system = np.eye(count) - transitions[:, :count]
    time = scientific_call('numpy', np.linalg.solve, system, durations.sum(axis=1))
    high = np.r_[np.linalg.solve(system, transitions[:, -1]), 0, 1]
    joint = np.linalg.solve(system, durations @ high)
    return targets, np.r_[time, 0, 0], high, np.r_[joint, 0, 0]


def profiles(case: TubeCase, resolution: int, *, divisions: int) -> dict:
    """Propagate the two local restart laws on this frozen tube."""
    spacing = (F(3, 16) if case.name == 'straight' else F(1, 4)) / divisions
    first, last = (
        int(b[case.axis] * resolution) for b in (case.box.lower, case.box.upper)
    )
    stride = int(spacing * resolution)
    if stride * F(1, resolution) != spacing or stride % 2 or (last - first) % stride:
        raise ValueError('Landmarks and cap preparations must align with the grid')
    milestones = list(range(first, last + 1, stride))
    grid = _grid(case, resolution)
    centers, from_band, launch = {}, {}, {}
    for a, p, b in zip(milestones, milestones[1:-1], milestones[2:]):
        points = {k: i for k, i in grid.launches.items() if grid.levels[i] == p}
        result = band(
            grid, a, b, (p,), points=points, spectral=p == (first + last) // 2
        )
        centers[p] = result.laws[p]
        from_band[p] = result.transfers
        launch.update({k: ((a, b), result.laws[k]) for k in points})
    for a, b in zip(milestones, milestones[1:]):
        points = {k: i for k, i in grid.launches.items() if a < grid.levels[i] < b}
        if points:
            result = band(grid, a, b, (), points=points)
            launch.update({k: ((a, b), result.laws[k]) for k in points})
    left, right = milestones[1], milestones[-2]
    from_cap = {
        'low': band(grid, first, left, ((first + left) // 2,)).transfers[left],
        'high': band(grid, right, last, ((right + last) // 2,)).transfers[right],
    }
    local = {}
    for a, p, b in zip(milestones, milestones[1:-1], milestones[2:]):
        row = centers[p]
        uniform = grid.storage[row.sites] / grid.storage[row.sites].sum()
        preparations = {
            'from_low': from_cap['low'] if a == first else from_band[a][p],
            'from_high': from_cap['high'] if b == last else from_band[b][p],
        }
        laws = {'uniform': _summary(row, uniform)}
        for side, arrival in preparations.items():
            if not np.array_equal(row.sites, arrival.sites):
                raise ArithmeticError(
                    'Incoming and outgoing laws use different section sites'
                )
            laws[side] = _summary(row, arrival.weights, arrival.probability)
        local[p] = dict(laws=laws, low_nm=a / resolution, high_nm=b / resolution)
    whole_tube = {}
    for mode in ('uniform', 'entry_side'):
        targets, time, high, joint = _renewal(local, milestones, mode)
        starts = {}
        for name, ((a, b), law) in launch.items():
            ends = targets(a, b)
            p = law.probability[0]
            t = float(law.first.sum() + p @ time[ends])
            q = float(p @ high[ends])
            m = float(law.first[0] @ high[ends] + p @ joint[ends])
            starts[name] = dict(
                mean_ns=t,
                exit_high=q,
                conditional_low_ns=conditional_time(1 - q, t - m),
                conditional_high_ns=conditional_time(q, m),
            )
        whole_tube[mode] = starts
    return dict(
        cells_per_nm=resolution,
        spacing_nm=str(spacing),
        sites=len(grid.levels),
        represented_sites=int(grid.storage.sum()),
        local={str(p / resolution): row for p, row in local.items()},
        whole_tube=whole_tube,
    )


def _dfn(case, row):
    data = native_data(case.model, backend='python')
    graph = data.dfn.region_graph
    if graph is None or len(graph['components']) != 1:
        raise ArithmeticError(
            'The band study requires the original finite wet component'
        )
    atoms = {a.source_id: a.center[case.axis] for a in case.model.atoms}
    mapped = {}
    for x in row['local']:
        axial = F(x)
        at = locate(data, point([axial if i == case.axis else F(0) for i in range(3)]))
        patches = [
            i
            for i in at['patch_ids']
            if all(atoms[a] == axial for a in graph['patches'][i]['atom_indices'])
        ]
        mapped[x] = dict(region_ids=at['region_ids'], original_axial_patch_ids=patches)
    return dict(
        result_key=data.dfn.parameters['result_key'],
        landmarks=mapped,
        source_attribution=data.attribution,
    )


def compare(observed, fixed):
    """Score the two reduced models without reusing held-out trajectory times."""
    return {
        mode: dict(
            relative_mean_error=max(
                abs(row['mean_ns'] / fixed[k]['mean_ns'] - 1)
                for k, row in starts.items()
            ),
            exit_high_error=max(
                abs(row['exit_high'] - fixed[k]['exit_high'])
                for k, row in starts.items()
            ),
        )
        for mode, starts in observed.items()
    }


@attributed('component_analysis', route='benchlab')
def study(name: str, resolutions: tuple[int, ...]) -> dict:
    """Replay both landmark spacings and attach the original DFN identity."""
    if (
        sha256((EVIDENCE / 'entry_band_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The entry analysis protocol changed')
    blob = (CASE / 'diffusive_clock_v1.json.gz').read_bytes()
    if sha256(blob).hexdigest() != BASELINE:
        raise ValueError('The scored whole-tube reference changed')
    case = read_case(name)
    baseline = json.loads(gzip.decompress(blob))['observations']
    fixed = baseline[
        'straight_reference' if name == 'straight' else 'held_out_reference'
    ]
    if fixed['model_sha256'] != case.model.digest or not fixed['resolution_agreed']:
        raise ValueError('The physical clock tube differs from the checked reference')
    rows = {}
    for divisions in (1, 2):
        trials = []
        for n in resolutions:
            row = profiles(case, n, divisions=divisions)
            row['scores'] = compare(row['whole_tube'], fixed['grids'][-1]['starts'])
            trials.append(row)
            print(name, divisions, n, row['scores'], flush=True)
        rows[str(divisions)] = dict(grids=trials, dfn=_dfn(case, trials[-1]))
    return dict(
        schema='topomt.benchlab.tube-entry-bands/1',
        case=name,
        protocol_sha256=PROTOCOL,
        reference_sha256=BASELINE,
        model_sha256=case.model.digest,
        divisions=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--resolutions', nargs='+', type=int, default=(128, 256))
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh entry-band study path')
    _write(args.output, study(args.case, tuple(args.resolutions)))
