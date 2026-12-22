"""Check shelf landing paths, wall detachment and passage to a supplied core."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import exp, fsum, pi
from pathlib import Path
from typing import Literal

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from devtools.benchlab import interior_wall_join as detached
from devtools.benchlab import surface_pass as floor
from devtools.benchlab.corridor_path import trace
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.pinhole_kinetics import conditional_time, moments
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import Atom, Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
    segment_is_free,
)
from topomt._ackredit import attributed, scientific_call

CASE = floor.CASE.parent / 'surface_shelf_to_core'
PROTOCOL = 'b3210fb04f0d7fcbb42ef7ad883afaf5a9c9cd9bbc539d5413af654b50d8b1f6'
CASES = ('attached', 'detached', 'flat')
UNIT = F(1, 4)
PROBES = (3 * UNIT / 8, 5 * UNIT / 16)
LAYER = F(1, 20)
WIDE = F(3, 32)
HALF_PATCH = F(1, 65536)
LANDINGS = ('middle', 'north', 'south')
OUTCOMES = ('core', 'detach', 'ocean', 'recross')


def _finite_strip(resolution: int) -> list[float]:
    """Reflect at the bottom and right edges of a unit-width rectangular strip."""
    length = 4 * resolution
    grid = [(x, y) for x in range(1, length + 1) for y in range(resolution)]
    ids = {xy: i for i, xy in enumerate(grid)}
    rows, cols, values = [], [], []
    rhs = np.zeros(len(grid))
    for (x, y), i in ids.items():
        rows.append(i)
        cols.append(i)
        values.append(4)
        for u, v in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)):
            if u == 0:
                rhs[i] += 1
            elif v != resolution:
                neighbor = (min(u, 2 * length - u), abs(v))
                rows.append(i)
                cols.append(ids[neighbor])
                values.append(-1)
    matrix = coo_matrix((values, (rows, cols)), shape=(len(grid), len(grid))).tocsr()
    solution = scientific_call('scipy', spsolve, matrix, rhs)
    return [float(solution[ids[x, 0]]) for x in (resolution, 2 * resolution)]


@attributed('component_analysis', route='benchlab')
def capture_strip() -> dict:
    """Compare the known reflecting strip series with refined discrete solves."""

    def term(n, x):
        k = (2 * n + 1) * pi / 2
        reflected_ratio = exp(-k * x) * (1 + exp(-2 * k * (4 - x))) / (1 + exp(-8 * k))
        return (4 / pi) * (-1) ** n * reflected_ratio / (2 * n + 1)

    exact = [fsum(term(n, x) for n in range(32)) for x in (1, 2)]
    grids = []
    for n in (12, 24, 48):
        values = _finite_strip(n)
        grids.append(
            dict(
                cells_per_thickness=n,
                probabilities=values,
                max_absolute_error=max(
                    abs(x - y) for x, y in zip(values, exact, strict=True)
                ),
            )
        )
    return dict(series=exact, grids=grids)


def _fixture(case: str, probe: F) -> tuple[Model, dict, F]:
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The shelf-to-core protocol changed')
    if case == 'detached':
        base, parameters, variant = detached.fixture()
        shift = F(variant['floor_half_shift_lattice_units'])
    else:
        base, parameters = floor.fixture()
        shift = F(0)
    radius = UNIT * F(parameters['floor_radius_lattice_units'])
    filled = [-(1 + shift)] + ([F(1)] if case == 'flat' else [])
    ids = range(len(base.atoms), len(base.atoms) + len(filled))
    sites = tuple(
        Atom(i, point((x * UNIT, 0, 0)), radius)
        for i, x in zip(ids, filled, strict=True)
    )
    return (
        replace(base, atoms=base.atoms + sites, probe=probe, source_sha256=PROTOCOL),
        parameters,
        shift,
    )


def _lift(model, source, x, y):
    return floor._lifted(x, y, model, UNIT, source)[0]


def _line(model, source, start, end):
    axis = 0 if start[0] != end[0] else 1
    fixed = 1 - axis
    if start[fixed] != end[fixed]:
        raise ValueError('A lifted leg must run in one projected direction')
    route = []
    for v in floor._stations(start[axis], end[axis], F(1, 32)):
        xy = list(start)
        xy[axis] = v
        route.append(_lift(model, source, *xy))
    return route


def _patch(model, center):
    x, y, z = center
    bounds = tuple((v - HALF_PATCH, v + HALF_PATCH) for v in (x, y))
    corners = [point((a, b, z)) for a, b in product(*bounds)]
    if not all(contains(model.domain, p) for p in corners):
        raise ArithmeticError('Landing patch leaves the hull')
    cover = []
    for atom in model.atoms:
        a, b, c = atom.center
        minimum = sum(
            max(lo - q, F(0), q - hi) ** 2
            for (lo, hi), q in zip(bounds, (a, b), strict=True)
        )
        minimum += (c - z) ** 2
        r = atom.radius + model.probe
        if minimum <= r**2:
            raise ArithmeticError('Landing patch contacts an expanded ball')
        if c == 0 and all(_squared(p, atom.center) < (r + LAYER) ** 2 for p in corners):
            cover.append(atom.source_id)
    if not cover:
        raise ArithmeticError('Landing patch has no certified floor-layer support')
    return dict(
        center_nm=list(map(str, center)),
        area_nm2=str((2 * HALF_PATCH) ** 2),
        support_atoms=cover,
    )


def _keep_path(model, positions, *, layer=False):
    parts = []
    for a, b in zip(positions, positions[1:]):
        if not segment_is_free(model, a, b):
            raise ArithmeticError(f'Obstructed segment {a}–{b}')
        if layer:
            covered = [
                atom.source_id
                for atom in model.atoms
                if atom.center[2] == 0
                and max(_squared(a, atom.center), _squared(b, atom.center))
                < (atom.radius + model.probe + LAYER) ** 2
            ]
            if not covered:
                raise ArithmeticError('The segment lacks a floor-layer witness')
            parts.append(covered)
    return dict(points_nm=[list(map(str, p)) for p in positions], layer_support=parts)


def _geometry(case, model, source, shift):
    left, right = -1 - shift, 1 + shift
    ports = {
        name: (left, y)
        for name, y in zip(LANDINGS, (F(0), F(1, 2), F(-1, 2)), strict=True)
    }
    positions = {k: _lift(model, source, *xy) for k, xy in ports.items()}
    patches = {k: _patch(model, p) for k, p in positions.items()}
    paths = {}

    def line(name, a, b, layer):
        route = _line(model, source, a, b)
        paths[name] = _keep_path(model, route, layer=layer)
        return route[-1]

    for side in LANDINGS[1:]:
        line(f'middle_to_{side}', ports['middle'], ports[side], True)
    positions['shelf_exit'] = line('north_to_ocean', ports['north'], (left, 1), True)

    for source_name in ('middle', 'south'):
        p = positions[source_name]
        high = point((*p[:2], UNIT * F(7, 4)))
        if any(
            _squared(high, a.center) <= (a.radius + model.probe + LAYER) ** 2
            for a in model.atoms
        ):
            raise ArithmeticError(
                'The detachment path must leave the atomic wall layer'
            )
        paths[f'{source_name}_to_detach'] = _keep_path(model, [p, high])

    if positions['middle'][2] <= UNIT:
        raise ArithmeticError('Expected the raised, filled shelf site')
    if case == 'flat':
        missing_site, old_source = floor.fixture()
        old = _lift(replace(missing_site, probe=model.probe), old_source, F(1), F(0))
        atom = model.atoms[-1]
        radius = atom.radius + model.probe
        old_corners = [
            point((old[0] + x, old[1] + y, old[2]))
            for x, y in product((-HALF_PATCH, HALF_PATCH), repeat=2)
        ]
        if not all(_squared(p, atom.center) < radius**2 for p in old_corners):
            raise ArithmeticError('The old core should be covered by the filled site')
        wall = dict(status='no_core_on_declared_support', covered_atom=atom.source_id)
        return positions, patches, paths, wall

    positions['core'] = _lift(model, source, right, F(0))
    if positions['core'][2] >= UNIT:
        raise ArithmeticError('The declared core is no longer below the shelf')
    for side, y in [('north', F(1, 2)), ('south', F(-1, 2))]:
        entrance = (F(3, 4) + shift, y)
        named = f'entrance_{side}'
        if case == 'attached':
            positions[named] = line(f'{side}_to_entrance', ports[side], entrance, True)
        else:
            positions[named] = _lift(model, source, *entrance)
        along = _line(model, source, entrance, (right, y))
        approach = _line(model, source, (right, y), (right, F(0)))
        paths[f'{named}_to_core'] = _keep_path(model, along + approach[1:])
        positions[f'{named}_exit'] = line(
            f'{named}_to_ocean', entrance, (entrance[0], 2 * y), False
        )

    if case == 'attached':
        wall = dict(status='connected')
    else:
        gap = min(abs(a.center[0]) - a.radius - model.probe for a in model.atoms)
        if gap < LAYER or gap >= WIDE:
            raise ArithmeticError(
                'The registered wall layers must bracket the plane margin'
            )
        a, b = (positions[k] for k in ('middle', 'core'))
        height = 3 * UNIT / 2
        paths['over_wall_gap'] = _keep_path(
            model, [a, point((*a[:2], height)), point((*b[:2], height)), b]
        )
        wall = dict(
            status='separate', plane_clearance_nm=str(gap), wide_status='unresolved'
        )
    return positions, patches, paths, wall


def _walk(paths):
    links = dict(
        middle={
            'north': 'middle_to_north',
            'south': 'middle_to_south',
            'detach': 'middle_to_detach',
        },
        north={'middle': 'middle_to_north', 'ocean': 'north_to_ocean'},
        south={'middle': 'middle_to_south', 'detach': 'south_to_detach'},
    )
    for side in ('north', 'south'):
        incoming = f'{side}_to_entrance'
        if incoming in paths:
            gate = f'entrance_{side}'
            links[side][gate] = incoming
            links[gate] = {
                'core': f'{gate}_to_core',
                'ocean': f'{gate}_to_ocean',
                'recross': incoming,
            }
    if any(path not in paths for row in links.values() for path in row.values()):
        raise ArithmeticError('An offered transition lacks a certified spatial path')
    ids = {name: i for i, name in enumerate(links)}
    q = np.zeros((len(ids), len(ids)))
    b = np.zeros((len(ids), len(OUTCOMES)))
    entrance = np.zeros(len(ids))
    for name, destinations in links.items():
        i, weight = ids[name], 1 / len(destinations)
        for other in destinations:
            if other in ids:
                q[i, ids[other]] += weight
                if other.startswith('entrance_'):
                    entrance[i] += weight
            else:
                b[i, OUTCOMES.index(other)] += weight
    hit, times = scientific_call('numpy', moments, q, b, np.ones(len(ids)))
    entry = np.linalg.solve(np.eye(len(ids)) - q, entrance)
    alive = np.eye(len(ids))
    total = np.zeros_like(hit)
    time_total = np.zeros_like(times)
    propagated_entry = np.zeros_like(entry)
    for step in range(1, 513):
        exits = alive @ b
        total += exits
        time_total += step * exits
        propagated_entry += alive @ entrance
        alive = alive @ q
        tail = alive.sum(axis=1)
        if tail.max() < 1e-12:
            break
    error = max(
        float(np.max(np.abs(hit - total))),
        float(np.max(np.abs(entry - propagated_entry))),
    )
    time_error = float(np.max(np.abs(times - time_total)))
    if tail.max() >= 1e-12 or error > 2e-12 or time_error > 1e-10:
        raise ArithmeticError('The walk and finite propagation disagree')
    return links, {
        name: dict(
            entrance_probability=entry[i].item(),
            outcomes=dict(zip(OUTCOMES, hit[i].tolist(), strict=True)),
            conditional_steps_to_core=conditional_time(hit[i, 0], times[i, 0]),
            propagation_tail=tail[i].item(),
            propagation_error=error,
            joint_step_error=time_error,
        )
        for name, i in ids.items()
        if name in LANDINGS
    }


@attributed('component_analysis', route='benchlab')
def study(case: str, probe: F, *, backend: Literal['python', 'rust']) -> dict:
    """Check the supplied paths independently and bind all ports to one strict DFN."""
    model, source, shift = _fixture(case, probe)
    ports, patches, paths, wall = _geometry(case, model, source, shift)
    if any(not point_is_free(model, p) for p in ports.values()):
        raise ArithmeticError('A declared port lacks point clearance')
    checked = CheckedTopology(model, topology_certificate(model))
    pairs = [('middle', 'core')] if 'core' in ports else []
    oracle = checked.query_anchors(anchors=ports, pairs=pairs)
    locations = oracle['locations']
    if (
        checked.result['n_components'] != 1
        or None in {r['region_id'] for r in locations.values()}
        or {k for k, r in locations.items() if r['boundary_patch_id'] is not None}
        != {k for k in ports if k.endswith('_exit')}
    ):
        raise ArithmeticError(
            'The independent reference changed port or hull ownership'
        )
    if pairs and not oracle['pairs'][0]['connected']:
        raise ArithmeticError('The independent reference lost the interior connection')
    data = native_data(model, backend=backend)
    graph = data.dfn.region_graph
    if graph is None:
        raise ArithmeticError('The study needs a strict wet region graph')
    located = {name: locate(data, p) for name, p in ports.items()}
    component_ids = {r['component_id'] for r in located.values()}
    if len(graph['components']) != 1 or component_ids != {graph['components'][0]['id']}:
        raise ArithmeticError('The shelf ports do not share one finite wet component')
    hull_patches = {
        i: opening['id'] for opening in graph['openings'] for i in opening['patch_ids']
    }
    for name, row in located.items():
        expected = name.endswith('_exit')
        if (row['hull'] == 'boundary') != expected or bool(
            hull_patches.keys() & row['patch_ids']
        ) != expected:
            raise ArithmeticError(
                'Port ownership does not match the specified stopping surface'
            )
    links, walk = _walk(paths)
    for name, path in paths.items():
        if not (path['layer_support'] or name == 'over_wall_gap'):
            continue
        walked = trace(model, data, [point(list(map(F, p))) for p in path['points_nm']])
        path['dfn_trace_sha256'] = record_digest(walked['segments'])
        path['dfn_crossed_patches'] = sorted(
            {
                p
                for segment in walked['segments']
                for interval in segment
                for p in interval['patches']
            }
        )
    return dict(
        case=case,
        model_sha256=model.digest,
        probe_nm=str(probe),
        thickness_nm=str(LAYER),
        topology_certificate_sha256=oracle['topology_certificate_sha256'],
        result_key=data.dfn.parameters['result_key'],
        source_attribution=data.attribution,
        independent_ports={
            k: {field: r[field] for field in ('region_id', 'boundary_patch_id')}
            for k, r in locations.items()
        },
        source_regions={name: row['region_ids'] for name, row in located.items()},
        source_openings={
            name: dict(
                opening_ids=sorted(
                    {hull_patches[i] for i in hull_patches.keys() & row['patch_ids']}
                ),
                patch_ids=sorted(hull_patches.keys() & row['patch_ids']),
            )
            for name, row in located.items()
            if name.endswith('_exit')
        },
        landings=patches,
        paths=paths,
        wall_reach=wall,
        free_core_route=bool(pairs),
        transitions=links,
        walk=walk,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh evidence path')
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.shelf-to-core/1',
            protocol_sha256=PROTOCOL,
            strip=capture_strip(),
            cases={
                name: [study(name, r, backend=args.backend) for r in PROBES]
                for name in CASES
            },
        ),
    )
