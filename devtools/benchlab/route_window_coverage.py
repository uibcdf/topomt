"""Bound lateral escape over complete, independently verified synthetic routes."""

import argparse
import json
from fractions import Fraction as F
from itertools import pairwise
from math import ceil, floor
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_study import _receive
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import LOCAL_REFERENCE, LOCAL_SHA, _snapshot
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.route_window_policy import (
    _axis_ends,
    _coordinates,
    _path,
    _transfer_inputs,
    _tube_ends,
    _WindowStudy,
)
from devtools.benchlab.simple_cubic_lattice import model_at
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.polytope import _canonical, _vertices
from topomt.dfnd.core.probe_regions import along, dot, sub
from topomt.dfnd.feature_route_access import _length

PROTOCOL = local.ROOT / 'devguide/DFND/route_window_coverage_protocol.md'
PROTOCOL_SHA = '447d1e492ab474a9d495d891e8d741b16dec156d1cccbfa6de179b5d12ffe8b7'
_CLOSED = ('no_hull_access', 'terminal_only')


def _partition(observe, h_lower, h_upper):
    """Cover one leg with disjoint ranges implied by nested windows."""

    def bound(a, b, remaining):
        middle = (a + b) / 2
        outer = observe(middle, (a - h_upper, b + h_upper))
        inner = None
        if outer['status'] in _CLOSED:
            status = 'confined'
        else:
            inner = observe(middle, (b - h_lower, a + h_lower))
            if inner['status'] == 'lateral_access':
                status = 'lateral_access'
            elif remaining:
                yield from bound(a, middle, remaining - 1)
                yield from bound(middle, b, remaining - 1)
                return
            else:
                status = 'unresolved'
        yield dict(start=a, end=b, status=status, outer=outer, inner=inner)

    count = ceil(1 / h_lower)
    for i in range(count):
        yield from bound(F(i, count), F(i + 1, count), 2)


def _width_bounds(probe, length):
    lo, hi = length
    if lo == hi:
        return probe / lo, probe / lo
    scale = 1 << 30
    return F(floor(probe / hi * scale), scale), F(ceil(probe / lo * scale), scale)


def _certify_lateral(study, normal, limits, row, path):
    lo, hi = (dot(normal, p) for p in limits)
    if (
        row['status'] != 'lateral_access'
        or study.roles_at(study.access.scaled(path[-1])) != {'lateral'}
        or not all(lo <= dot(normal, p) <= hi for p in path)
    ):
        raise ArithmeticError(
            'The route window disagrees with the independent lateral path'
        )
    row['reference'] = dict(lateral_path_nm=_path(study.model, path))


def _lattice_reference(rows_x):
    midpoints = [(a + b) / 2 for a, b in pairwise(rows_x)]

    def check(study, station, normal, limits, row):
        lo = max(rows_x[0], limits[0][0])
        hi = min(rows_x[-1], limits[1][0])
        q = F(1, 4)
        radius = study.model.atoms[0].radius + study.model.probe
        x = max(
            [lo, hi, *(m for m in midpoints if lo <= m <= hi)],
            key=lambda x: min(abs(x - v) for v in rows_x),
        )
        power = min((x - v) ** 2 for v in rows_x) + q**2 - radius**2
        if power > 0:
            _certify_lateral(
                study, normal, limits, row, (station, (x, q, q), (x, 2 * q, q))
            )
        elif row['status'] not in _CLOSED:
            raise ArithmeticError(
                'The lattice window disagrees with full lateral coverage'
            )
        else:
            row['reference'] = dict(side_cover_power_upper_nm2=str(power))

    return check


def _upward(study, station, normal, limits, row):
    end = local.vertical_exit(study.model, station)
    if end is None:
        raise ArithmeticError('The groove lost its independently covered upward path')
    _certify_lateral(study, normal, limits, row, (station, end))


def _crossing_reference(tip):
    def check(study, station, normal, limits, row):
        x, z = F('.032'), F('.02')
        if limits[0][0] <= x <= limits[1][0]:
            path = (station, (x, F(0), F(0)), (x, F(0), z), (x, tip[1], z))
            _certify_lateral(study, normal, limits, row, path)

    return check


def _tube_reference(hull, covered_z):
    def check(study, station, normal, limits, row):
        lo, hi = (dot(normal, p) for p in limits)
        caps = (_canonical((*(-v for v in normal), -lo)), _canonical((*normal, hi)))
        vertices = _vertices(hull + caps, HullLimits())
        a, b = min(p[2] for p in vertices), max(p[2] for p in vertices)
        if covered_z[0] <= a and b <= covered_z[1]:
            if row['status'] != 'no_hull_access':
                raise ArithmeticError(
                    'The tube window disagrees with the covered hull band'
                )
            row['reference'] = dict(covered_hull_z_nm=[str(a), str(b)])

    return check


def _profile(topo, parent, model, route, backend, axis, ends, check):
    study = _WindowStudy(topo, parent, model, axis, backend, ends, route)
    if any(
        study.access.locate(study.access.scaled(p))['component_id']
        != study.access.parent['id']
        for p in route
    ):
        raise ArithmeticError(
            'A checked route vertex lacks the selected original owner'
        )
    legs, leaves = [], []
    cursor = [F(0), F(0)]
    totals = {
        name: [F(0), F(0)] for name in ('confined', 'lateral_access', 'unresolved')
    }
    for i, (a, b) in enumerate(pairwise(route)):
        direction = sub(b, a)
        length = _length(direction)
        h_lower, h_upper = _width_bounds(model.probe, length)
        legs.append(dict(half_width_parameter=list(map(str, (h_lower, h_upper)))))

        def observe(station, window):
            p = along(a, b, station)
            limits = tuple(along(a, b, t) for t in window)
            hit = study.access.locate(study.access.scaled(p))
            row = (
                study.oriented_window(p, direction, limits)
                if hit['hull'] == 'interior'
                and hit['component_id'] == study.access.parent['id']
                else dict(status='unresolved', reason='no_interior_route_station')
            )
            if 'reason' not in row:
                check(study, p, direction, limits, row)
            return dict(row, slab_nm=_coordinates(limits), station_nm=list(map(str, p)))

        for row in _partition(observe, h_lower, h_upper):
            start, end = row['start'], row['end']
            for k in range(2):
                totals[row['status']][k] += (end - start) * length[k]
            leaves.append(
                dict(
                    row,
                    segment_index=i,
                    start=str(start),
                    end=str(end),
                    arc_start_nm=[
                        str(o + start * d) for o, d in zip(cursor, length, strict=True)
                    ],
                    arc_end_nm=[
                        str(o + end * d) for o, d in zip(cursor, length, strict=True)
                    ],
                )
            )
        cursor = [x + d for x, d in zip(cursor, length, strict=True)]
    if _snapshot(topo) != study.snapshot:
        raise ArithmeticError(
            'The route evaluation changed the captured wet, dry or public result'
        )
    return dict(
        model_sha256=model.digest,
        feature_id=parent.feature_id,
        state=study.snapshot,
        route_nm=study.route_nm,
        terminal_sides=study.terminals,
        full_width_nm=str(2 * model.probe),
        legs=legs,
        intervals=leaves,
        route_length_nm=list(map(str, cursor)),
        lengths_nm={name: list(map(str, v)) for name, v in totals.items()},
    )


def _lattice(backend, size):
    if size == 'rectangle':
        _, model, route = _transfer_inputs()
    else:
        model = model_at(size)
        route = [(x, F(1, 4), F(1, 4)) for x in (-F(1, 2), F(1, 2))]
    topo, _, (parent,), _ = _capture(model, backend)
    rows_x = sorted({a.center[0] for a in model.atoms})
    return _profile(
        topo,
        parent,
        model,
        route,
        backend,
        0,
        _axis_ends(model, 0),
        _lattice_reference(rows_x),
    )


def _crossing(backend):
    model, tips, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    route = [tips['west'], tips['east']]
    return _profile(
        topo,
        parent,
        model,
        route,
        backend,
        0,
        _axis_ends(model, 0),
        _crossing_reference(tips['north']),
    )


def _passage(name, backend):
    original = local.model_for(name, 1.4)
    topo, _, model = _receive(name, 1.4, backend, original)
    (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
    if name == local.GROOVE:
        route = [(F(i, 20), F(0), F(11, 20)) for i in (-9, 9)]
        return _profile(topo, parent, model, route, backend, 0, None, _upward)
    archive = json.loads(local._checked_bytes(LOCAL_REFERENCE, LOCAL_SHA))
    row = next(r for r in archive['cases'][name] if r['probe_A'] == 1.4)
    if (
        row['model_sha256'] != original.digest
        or model.probe < original.probe
        or any(
            a.center != b.center or a.radius < b.radius
            for a, b in zip(model.atoms, original.atoms, strict=True)
        )
    ):
        raise ArithmeticError(
            'The received tube does not inherit its reference barrier'
        )
    covered_z = tuple(map(F, row['wall_cover']['z_nm']))
    return _profile(
        topo,
        parent,
        model,
        local.tube_path(model),
        backend,
        2,
        _tube_ends(model),
        _tube_reference(domain_planes(model), covered_z),
    )


def replay(backend: Literal['python', 'rust']) -> dict:
    """Run the six frozen synthetic profiles and return their interval evidence."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    cases = {}
    for name, run in (
        ('four_arm_crossing', lambda: _crossing(backend)),
        ('cubic_lattice_tangent', lambda: _lattice(backend, 3)),
        ('cubic_lattice_shared_opening', lambda: _lattice(backend, 1)),
        ('rectangular_lattice_transfer', lambda: _lattice(backend, 'rectangle')),
        (local.GROOVE, lambda: _passage(local.GROOVE, backend)),
        (local.TUBE, lambda: _passage(local.TUBE, backend)),
    ):
        tick = perf_counter()
        cases[name] = run()
        print(
            name,
            len(cases[name]['intervals']),
            f'{perf_counter() - tick:.2f}s',
            flush=True,
        )
    return dict(
        schema='topomt.benchlab.route-window-coverage/1',
        protocol_sha256=PROTOCOL_SHA,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh output path')
    _write(args.output, replay(args.backend))
