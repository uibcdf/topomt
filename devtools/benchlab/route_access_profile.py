"""Qualify bounded access and wall profiles along explicit synthetic routes."""

import argparse
import gzip
import json
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_study import _receive
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import LOCAL_REFERENCE, LOCAL_SHA, _snapshot
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import model_at
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.verify.polytope import _canonical, _vertices
from topomt import pyunitwizard as puw

PROTOCOL = local.ROOT / 'devguide/DFND/route_access_profile_protocol.md'
PROTOCOL_SHA = 'bd3e3f28d430d172ddcc4e18fd96581f56a6ad5e88b8fea5ebaf60f9e82ba80f'
ARTIFACTS = local.ARTIFACTS
CONNECTED_SHA = '41ffefcbf8a6f60ae12e15cdc8b62f7d3570461168fc9c7952b1329244e5e8e9'
WALL_SHA = '8806c8e422d4a4a5ebb3f3aa3cf71c1c1532f8fc82791ccc0389abea584bbbb9'


def _area(measurement):
    return [str(F(puw.get_value(v, to_unit='nm**2'))) for v in measurement['interval']]


def _wall(boundary):
    wall = boundary['wall']
    return dict(
        wall=_area(wall['wall']),
        contact=_area(wall['contact']),
        atoms={
            i: dict(
                wall=_area(o['wall']),
                contact=_area(o['contact']),
                incident_dry_bank_ids=o['incident_dry_bank_ids'],
            )
            for i, o in wall['atoms'].items()
        },
        shores=len(boundary['shores']),
        dry_bank_ids=sorted(boundary['dry_banks']),
    )


def _read(topo, parent, model, path, intervals, backend):
    if not all(segment_is_free(model, a, b) for a, b in pairwise(path)):
        raise ArithmeticError(
            'The registered route failed independent steric clearance'
        )
    before = _snapshot(topo)
    start = perf_counter()
    result = topo.get_feature_route_access(
        parent.feature_id,
        puw.quantity([list(p) for p in path], 'nm'),
        intervals=intervals,
        include_boundary=True,
        backend=backend,
    )
    elapsed = perf_counter() - start
    if result['status'] != 'measured' or _snapshot(topo) != before:
        raise ArithmeticError('Route evaluation failed or changed the original support')
    print(
        parent.feature_id, len(result['intervals']), f'query={elapsed:.4f}s', flush=True
    )
    for key in ('scientific_attribution', 'source_attribution'):
        result.pop(key, None)
    lengths = {
        k: [str(F(puw.get_value(q, to_unit='nm'))) for q in v]
        for k, v in result['length_intervals'].items()
    }
    result['length_intervals'] = lengths
    for row in result['intervals']:
        if row['unresolved_hull_points'] or row['unassigned_piece_count']:
            raise ArithmeticError(
                'An independent control lost its original owning feature'
            )
        for key in ('arc_start', 'arc_end'):
            row[f'{key}_nm'] = [
                str(F(puw.get_value(v, to_unit='nm'))) for v in row.pop(key)
            ]
        row['boundary'] = _wall(row['boundary'])
    return dict(result, model_sha256=model.digest, state=before)


def _compare_window(row, record):
    selected = record['pieces'][str(record['selected_piece_id'])]
    if (
        row['status'] != record['status']
        or len(record['pieces']) != row['piece_count']
        or sorted(map(int, selected['openings'])) != sorted(row['openings'])
        or row['caps_reached'] != selected['caps_reached']
    ):
        raise ArithmeticError('A route interval differs from its certified slab')


def _compare_wall(window, record):
    walls = window['boundary']
    if (
        walls['wall'] != record['wall']
        or walls['contact'] != record['contact']
        or {str(i): o for i, o in walls['atoms'].items()} != record['atoms']
        or walls['dry_bank_ids'] != sorted(record['dry_banks'])
        or walls['shores'] != len(record['shores'])
    ):
        raise ArithmeticError(
            'A route interval differs from the checked wall and shore evidence'
        )


def _crossing(backend, connected, walls):
    model, _, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    path = [(F(-1, 20), 0, 0), (F(1, 20), 0, 0)]
    intervals = [(0, F('.8'), F(1)), (0, F('.89'), F(1))]
    profile = _read(topo, parent, model, path, intervals, backend)
    for row, lo, label in zip(
        profile['intervals'], ('3/100', '39/1000'), ('wide', 'narrow'), strict=True
    ):
        _compare_window(row, connected['crossing']['cases'][f'slab_{lo}'])
        _compare_wall(row, walls['cases'][f'crossing_{label}'])
    return profile


def _lattice(backend, connected, walls):
    model = model_at(3)
    topo, _, (parent,), _ = _capture(model, backend)
    path = [(F(s, 2), F(1, 4), F(1, 4)) for s in (-1, 1)]
    widths = tuple(F(i, 32) for i in (7, 6, 5))
    intervals = [(0, F(1, 2) - h, F(1, 2) + h) for h in widths]
    profile = _read(topo, parent, model, path, intervals, backend)
    for row, h in zip(profile['intervals'], widths, strict=True):
        _compare_window(row, connected['lattice']['cases'][str(h)])
        if h == F(3, 16):
            _compare_wall(row, walls['cases']['lattice_lane'])
    if profile['length_intervals']['no_hull_access'] != ['3/8', '3/8']:
        raise ArithmeticError('Nested no-access lanes have been counted twice')
    return profile


def _tube(backend, topo, parent, model, reference):
    path = local.tube_path(model)
    # Its two ends name terminal access. The eight central slabs lie wholly
    # in the independently covered hull band, even with oblique normals.
    segments = list(pairwise(path))
    selected = (0, *range(5, 13), len(segments) - 1)
    intervals = [(i, F(0), F(1)) for i in selected]
    profile = _read(topo, parent, model, path, intervals, backend)
    lo, hi = map(F, reference['wall_cover']['z_nm'])
    hull = domain_planes(model)
    for row in profile['intervals'][1:-1]:
        i = row['segment_index']
        a, b = segments[i]
        n = tuple(y - x for x, y in zip(a, b, strict=True))
        lower = _canonical(
            (*(-v for v in n), -sum(x * v for x, v in zip(a, n, strict=True)))
        )
        upper = _canonical((*n, sum(x * v for x, v in zip(b, n, strict=True))))
        vertices = _vertices(hull + (lower, upper), HullLimits())
        if not vertices or not all(lo <= v[2] <= hi for v in vertices):
            raise ArithmeticError(
                'An oblique route slab exceeds the independently covered band'
            )
        if row['status'] != 'no_hull_access' or row['caps_reached'] != [
            'lower',
            'upper',
        ]:
            raise ArithmeticError(
                'The tube route no longer matches the continuous wall cover'
            )
        row['reference_hull_z_range_nm'] = [
            str(f(v[2] for v in vertices)) for f in (min, max)
        ]
    first, *_, last = profile['intervals']
    if [
        sorted(first['openings']),
        sorted(last['openings']),
    ] != profile['endpoint_opening_ids'] or any(
        len(end) != 1 for end in profile['endpoint_opening_ids']
    ):
        raise ArithmeticError(
            'The end-to-end route no longer reaches its two terminal openings'
        )
    return profile


def _groove(backend, topo, parent, model, walls):
    path = [(F(i, 20), F(0), F(11, 20)) for i in (-9, -3, 3, 9)]
    profile = _read(topo, parent, model, path, None, backend)
    for row in profile['intervals']:
        if row['status'] != 'reaches_hull' or len(row['openings']) != 1:
            raise ArithmeticError(
                'The groove lost its independently proved strip of upward access'
            )
    _compare_wall(profile['intervals'][1], walls['cases'][local.GROOVE])
    return profile


def replay(backend: Literal['python', 'rust']) -> dict:
    """Compare the route with stored, independently qualified windows and barriers."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    connected = json.loads(
        gzip.decompress(
            local._checked_bytes(
                ARTIFACTS / 'connected_section_access_v1.json.gz',
                CONNECTED_SHA,
            )
        )
    )
    walls = json.loads(
        gzip.decompress(
            local._checked_bytes(
                ARTIFACTS / 'slab_boundary_v1.json.gz',
                WALL_SHA,
            )
        )
    )
    reference = json.loads(local._checked_bytes(LOCAL_REFERENCE, LOCAL_SHA))
    cases = dict(
        crossing=_crossing(backend, connected, walls),
        lattice=_lattice(backend, connected, walls),
    )
    for name in (local.TUBE, local.GROOVE):
        original = local.model_for(name, 1.4)
        topo, _, model = _receive(name, 1.4, backend, original)
        (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
        if name == local.TUBE:
            previous = next(
                row for row in reference['cases'][name] if row['probe_A'] == 1.4
            )
            if previous['model_sha256'] != original.digest or any(
                new.center != old.center
                or new.source_id != old.source_id
                or new.radius < old.radius
                for old, new in zip(original.atoms, model.atoms, strict=True)
            ):
                raise ArithmeticError(
                    'The continuous wall certificate needs the received steric support'
                )
            cases[name] = _tube(backend, topo, parent, model, previous)
        else:
            cases[name] = _groove(backend, topo, parent, model, walls)
    return dict(
        schema='topomt.benchlab.route-access-profile/1',
        protocol_sha256=PROTOCOL_SHA,
        connected_section_sha256=CONNECTED_SHA,
        slab_wall_sha256=WALL_SHA,
        local_exit_sha256=LOCAL_SHA,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use an unused output path')
    _write(args.output, replay(args.backend))
