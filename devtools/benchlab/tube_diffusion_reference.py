"""Solve an independent Cartesian diffusion reference on two atomic tubes."""

import argparse
import json
from dataclasses import dataclass
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import cg

from devtools.benchlab import square_window_reference as square
from devtools.benchlab import two_chamber_tube as chambers
from devtools.benchlab.pinhole_kinetics import conditional_time
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt._ackredit import attributed, scientific_call

EVIDENCE = Path(__file__).resolve().parents[2] / 'devguide/evidence/dfnd_tube_clock_v1'
PROTOCOL = '55ab679e91b960881ffc504527bf8419166a14be4aba7662a4dda8c20b62cbea'
REFINEMENT = 'd43dc39ab96ca97e9f9b5a24df7e8cb95220632d99a476cdb31dcf2a8bced6af'
CASES = ('straight', 'two_chambers')
LABELS = ('near_low', 'interior_low', 'center', 'interior_high', 'near_high')
DIFFUSION = F(1, 25)
CONTACT_MARGIN = 1e-14


@dataclass(frozen=True)
class TubeCase:
    """Atomic geometry with an axial coordinate and fixed preparations."""

    name: str
    model: Model
    axis: int
    box: Box
    starts: dict[str, tuple[F, F, F]]


def read_case(name: str) -> TubeCase:
    """Read the registered solids and independently certify covered sides."""
    if sha256((EVIDENCE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The tube clock protocol changed')
    if name == 'straight':
        model, axis = square.model('extension_7'), 2
        stations = (F(1, 32), F(3, 16), F(3, 4), F(21, 16), F(47, 32))
    elif name == 'two_chambers':
        model, axis = chambers.reference_model(13 / 64), 0
        stations = (-F(15, 32), -F(5, 16), F(0), F(5, 16), F(15, 32))
    else:
        raise ValueError('Unknown frozen tube case')
    box = bounding_box(model)
    transverse = [i for i in range(3) if i != axis]
    rings = sorted({a.center[axis] for a in model.atoms})
    corners = set(product(*[(box.lower[i], box.upper[i]) for i in transverse]))
    if len(model.atoms) != 4 * len(rings) or not set(box.vertices) <= {
        a.center for a in model.atoms
    }:
        raise ValueError('Expected complete rings and all corners of the center hull')
    for x in rings:
        if {
            tuple(a.center[i] for i in transverse)
            for a in model.atoms
            if a.center[axis] == x
        } != corners:
            raise ValueError('An expected ring corner is absent')
    max_gap = max(b - a for a, b in zip(rings, rings[1:]))
    max_width = max(box.upper[i] - box.lower[i] for i in transverse)
    if (max_gap**2 + max_width**2) / 4 >= min(
        (a.radius + model.probe) ** 2 for a in model.atoms
    ):
        raise ValueError('The at least two neighboring rings do not cover every side')
    starts = {
        label: point([x if i == axis else F(0) for i in range(3)])
        for label, x in zip(LABELS, stations, strict=True)
    }
    caps = [
        point([z if i == axis else F(0) for i in range(3)])
        for z in (box.lower[axis], box.upper[axis])
    ]
    if not segment_is_free(model, *caps):
        raise ValueError('The two axis windows must have a verified connecting path')
    return TubeCase(name, model, axis, box, starts)


def _positions(case: TubeCase, resolution: int, folded: bool):
    h = F(1, resolution)
    first = np.array([int(-((-x) // h)) for x in case.box.lower])
    last = np.array([int(x // h) for x in case.box.upper])
    if folded:
        first[[i for i in range(3) if i != case.axis]] = 0
    shape = tuple(last - first + 1)
    grid = np.ogrid[tuple(slice(a, b + 1) for a, b in zip(first, last, strict=True))]
    clearance = np.full(shape, np.inf)
    for atom in case.model.atoms:
        distance = sum(
            (g / resolution - float(x)) ** 2
            for g, x in zip(grid, atom.center, strict=True)
        )
        np.minimum(
            clearance,
            distance - float((atom.radius + case.model.probe) ** 2),
            out=clearance,
        )
    fitting = clearance > 0
    for ijk in np.argwhere(np.abs(clearance) < CONTACT_MARGIN):
        p = point([F(int(i), resolution) for i in (ijk + first)])
        fitting[tuple(ijk)] = point_is_free(case.model, p)
    ids = np.full(shape, -1, dtype=np.int32)
    ids[fitting] = np.arange(fitting.sum(), dtype=np.int32)
    coords = (np.argwhere(fitting) + first) / resolution
    return first, ids, coords


def _edges(model: Model, ids: np.ndarray, coords: np.ndarray):
    edges = []
    for axis in range(3):
        left = np.moveaxis(ids, axis, 0)[:-1]
        right = np.moveaxis(ids, axis, 0)[1:]
        active = (left >= 0) & (right >= 0)
        lo, hi = left[active], right[active]
        a, b = coords[lo], coords[hi]
        delta = b - a
        clearance = np.full(len(a), np.inf)
        for atom in model.atoms:
            center = np.asarray(atom.center, dtype=float)
            nearest = a - center
            nearest[:, axis] += np.clip(-nearest[:, axis], 0, delta[:, axis])
            value = np.einsum('ij,ij->i', nearest, nearest)
            np.minimum(
                clearance,
                value - float((atom.radius + model.probe) ** 2),
                out=clearance,
            )
        clear = clearance > 0
        for j in np.flatnonzero(np.abs(clearance) < CONTACT_MARGIN):
            clear[j] = segment_is_free(
                model,
                point([F(x) for x in a[j]]),
                point([F(x) for x in b[j]]),
            )
        edges.append((lo[clear], hi[clear]))
    return np.concatenate([e[0] for e in edges]), np.concatenate([e[1] for e in edges])


def _equations(case: TubeCase, resolution: int, folded: bool):
    if any((p * resolution).denominator != 1 for v in case.starts.values() for p in v):
        raise ValueError('A preparation falls between lattice sites')
    if any(
        (v[case.axis] * resolution).denominator != 1
        for v in (case.box.lower, case.box.upper)
    ):
        raise ValueError('A cap is outside the sampled lattice planes')
    first, ids, coords = _positions(case, resolution, folded)
    a, b = _edges(case.model, ids, coords)
    multiplicity = np.ones(len(coords))
    if folded:
        for axis in (i for i in range(3) if i != case.axis):
            multiplicity[coords[:, axis] > 0] *= 2
    weights = np.maximum(multiplicity[a], multiplicity[b])
    adj = coo_matrix(
        (np.r_[weights, weights], (np.r_[a, b], np.r_[b, a])),
        shape=(len(coords), len(coords)),
    ).tocsr()
    axis = coords[:, case.axis]
    low = axis == float(case.box.lower[case.axis])
    high = axis == float(case.box.upper[case.axis])
    interior = ~(low | high)
    inside = adj[interior][:, interior]
    _, labels = connected_components(inside, directed=False)
    launch = np.array(
        [
            ids[tuple(int(x * resolution) - first[i] for i, x in enumerate(p))]
            for p in case.starts.values()
        ]
    )
    mapping = np.full(len(coords), -1)
    mapping[interior] = np.arange(interior.sum())
    launch = mapping[launch] if np.all(launch >= 0) else np.array([-1])
    if np.any(launch < 0) or len(set(labels[launch])) != 1:
        raise ArithmeticError(
            'The spatial grid does not connect the fixed preparations'
        )
    selected = labels == labels[launch[0]]
    # Absorption terminates a path. Label the interior before adding cap edges.
    incident = adj[interior][selected]
    exits = np.column_stack(
        [np.asarray(incident[:, face].sum(axis=1)).ravel() for face in (low, high)]
    )
    if np.any(exits.sum(axis=0) <= 0):
        raise ArithmeticError('The resolved grid component needs both absorbing caps')
    inside = inside[selected][:, selected]
    degree = np.asarray(inside.sum(axis=1)).ravel() + exits.sum(axis=1)
    return (
        diags(degree, format='csr') - inside,
        exits,
        np.cumsum(selected)[launch] - 1,
        int(interior.sum() - selected.sum()),
        multiplicity[interior][selected],
    )


def observations(time, high, weighted_high, locations, weights, *, extra=None):
    """Combine mean, committor and exit-weighted time for one entry law."""
    t, p, m = (
        float(weights @ values[locations]) for values in (time, high, weighted_high)
    )
    return dict(
        mean_ns=t,
        exit_high=p,
        conditional_high_ns=conditional_time(p, m),
        conditional_low_ns=conditional_time(1 - p, t - m),
        **(extra or {}),
    )


@attributed('component_analysis', route='benchlab')
def reference(case: TubeCase, resolution: int, *, folded: bool = False) -> dict:
    """Solve times and splitting probabilities without using any DFN objects."""
    if folded:
        if (
            case.name != 'straight'
            or sha256((EVIDENCE / 'symmetry_refinement.md').read_bytes()).hexdigest()
            != REFINEMENT
        ):
            raise ValueError('Unregistered symmetry refinement')
        for a in case.model.atoms:
            for k in (i for i in range(3) if i != case.axis):
                mirror = tuple(-x if i == k else x for i, x in enumerate(a.center))
                if not any(
                    b.center == mirror and b.radius == a.radius
                    for b in case.model.atoms
                ):
                    raise ValueError('The atoms do not admit the declared reflection')
    matrix, exits, launches, excluded, storage = _equations(case, resolution, folded)
    preconditioner = diags(1 / matrix.diagonal(), format='csr')
    residues = []

    def solve(rhs):
        field, status = scientific_call(
            'scipy', cg, matrix, rhs, M=preconditioner, rtol=2e-12, atol=0, maxiter=8000
        )
        if status != 0:
            raise ArithmeticError(f'The independent solve did not converge ({status})')
        residues.append(float(np.max(np.abs(matrix @ field - rhs))))
        return field

    lifetime = solve(storage)
    timestep = float(1 / (DIFFUSION * resolution**2))
    time = lifetime * timestep
    high = solve(exits[:, 1])
    moment = solve(high * storage) * timestep
    # The inverse is nonnegative. Since each storage is at least one,
    # the weighted lifetimes dominate its row sums.
    amplification = lifetime.max() / (1 - residues[0])
    bound_q = amplification * residues[1]
    return dict(
        case=case.name,
        model_sha256=case.model.digest,
        protocol_sha256=PROTOCOL,
        cells_per_nm=resolution,
        transient_sites=len(exits),
        represented_sites=int(storage.sum()),
        folded=folded,
        excluded_sites=excluded,
        edges_to_caps=exits.sum(axis=0).astype(int).tolist(),
        starts={
            label: observations(time, high, moment, [i], np.ones(1))
            for label, i in zip(case.starts, launches, strict=True)
        },
        numerical_error_bound=dict(
            mean_ns=float(timestep * amplification * residues[0]),
            exit_high=float(bound_q),
            joint_high_ns=float(
                timestep * amplification * (residues[2] + bound_q * storage.max())
            ),
        ),
    )


def refinement(previous, current):
    """Measure discretization change separately from the linear solve residual."""
    pairs = [(previous['starts'][k], r) for k, r in current['starts'].items()]
    return dict(
        relative_time=max(
            abs(a['mean_ns'] - b['mean_ns']) / b['mean_ns'] for a, b in pairs
        ),
        exit_high=max(abs(a['exit_high'] - b['exit_high']) for a, b in pairs),
    )


def stable(change):
    return change['relative_time'] <= 0.03 and change['exit_high'] <= 0.02


def extend_reference(base, folded, check):
    """Append a finer quotient after cross-checking the reflected lattice."""
    original = next(g for g in base['grids'] if g['cells_per_nm'] == 64)
    if (
        any(
            base[k] != row[k]
            for row in (folded, check)
            for k in ('case', 'model_sha256', 'protocol_sha256')
        )
        or not folded['folded']
        or not check['folded']
        or check['cells_per_nm'] != original['cells_per_nm']
        or folded['cells_per_nm'] != 2 * base['grids'][-1]['cells_per_nm']
        or check['represented_sites'] != original['transient_sites']
        or check['edges_to_caps'] != original['edges_to_caps']
    ):
        raise ValueError('The folded and unfurled lattice identities do not match')
    equivalent = refinement(original, check)
    if max(equivalent.values()) > 1e-8:
        raise ArithmeticError('The folded lattice changed the reference solution')
    change = refinement(base['grids'][-1], folded)
    return base | dict(
        grids=[*base['grids'], folded],
        last_refinement=change,
        symmetry_equivalence=equivalent,
        resolution_agreed=stable(change),
    )


def survey(name: str, *, limit: int = 256) -> dict:
    """Refine through the preregistered limits, retaining unresolved outcomes."""
    case = read_case(name)
    grids = []
    for n in (32, 64, 128, 256):
        if n > limit:
            break
        grids.append(reference(case, n))
        change = refinement(*grids[-2:]) if len(grids) > 1 else None
        print(
            f'{name} h=1/{n}: {grids[-1]["transient_sites"]} sites, change={change}',
            flush=True,
        )
        if n >= 128 and stable(change):
            break
    delta = refinement(*grids[-2:]) if len(grids) >= 2 else None
    return dict(
        schema='topomt.benchlab.tube-diffusion-reference/1',
        case=name,
        model_sha256=case.model.digest,
        protocol_sha256=PROTOCOL,
        grids=grids,
        last_refinement=delta,
        resolution_agreed=bool(
            grids and grids[-1]['cells_per_nm'] >= 128 and stable(delta)
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--limit', type=int, choices=(32, 64, 128, 256), default=256)
    parser.add_argument('--folded-grid', type=int, choices=(64, 512, 1024))
    parser.add_argument('--extend', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh reference path')
    if args.extend and args.folded_grid is None:
        parser.error('An extension requires --folded-grid')
    if args.folded_grid is None:
        data = survey(args.case, limit=args.limit)
    else:
        case = read_case(args.case)
        data = reference(case, args.folded_grid, folded=True)
        if args.extend:
            base = json.loads(args.extend.read_text())
            data = extend_reference(base, data, reference(case, 64, folded=True))
    args.output.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
