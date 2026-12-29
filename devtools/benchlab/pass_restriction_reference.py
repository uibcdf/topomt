"""Certify passages and contact with the original hull under two virtual ceilings."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab import surface_pass as base
from devtools.benchlab import surface_wall_sweep as sweep
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.volume_request import VolumeRequest

PROTOCOL = 'f58be8c5907ad766c04d15fadcd8ac66320ebfaade83b2ae97169baf2f3d646f'
UNIT = F(1, 4)
HEIGHTS = (UNIT * F(73, 64), UNIT * F(147, 128))
REQUEST = VolumeRequest(absolute_nm3=F(1, 10**9))


def admits(height: F, spacing: F) -> bool:
    """Check clearance at the farthest point between two sites in lattice units."""
    return height**2 + (spacing / 2) ** 2 > F(5, 4) ** 2


def _rows(model):
    return sorted({a.center[1] for a in model.atoms if a.center[2] == 0})


def low_passes(model: Model, cap: F) -> list[str]:
    """Enumerate the two possible gaps of the middle plane up to a height in nm."""
    bottom, middle, top = _rows(model)
    if middle or cap >= UNIT * F(5, 4):
        raise ValueError('The central atom must separate the two low gaps')
    return [
        name
        for name, d in [('north', top), ('south', -bottom)]
        if admits(cap / UNIT, d / UNIT)
    ]


def windows(model: Model, cap: F) -> dict:
    """Return the twelve original side-wall test points and predicted fit."""
    xs = sorted({a.center[0] for a in model.atoms if a.center[2] == 0})
    ys = _rows(model)
    result = {}
    for name, x in [('west', xs[0]), ('east', xs[-1])]:
        for i, (u, v) in enumerate(zip(ys, ys[1:])):
            result[name + str(i)] = (
                point((x, (u + v) / 2, cap)),
                admits(cap / UNIT, (v - u) / UNIT),
            )
    for name, y in [('south', ys[0]), ('north', ys[-1])]:
        for i, (u, v) in enumerate(zip(xs, xs[1:])):
            result[name + str(i)] = (
                point(((u + v) / 2, y, cap)),
                admits(cap / UNIT, (v - u) / UNIT),
            )
    return result


def paths(case: str) -> dict:
    """Keep the original endpoints and substitute the earlier northern route when needed."""
    saved = base.read_reference()['routes']
    paths = {
        name: [point(tuple(map(F, p))) for p in saved[src]['points_nm']]
        for name, src in [('north', 'north'), ('south', 'south'), ('upper', 'bypass')]
    }
    left, right = paths['upper'][0], paths['upper'][-1]
    if case == 'asymmetric':
        y, z = UNIT * F(5, 8), UNIT * F(9, 8)
        paths['north'] = [
            left,
            point((-UNIT, 0, z)),
            point((-UNIT, y, z)),
            point((0, y, z)),
            point((UNIT, y, z)),
            point((UNIT, 0, z)),
            right,
        ]
    for name, start in [('left', left), ('right', right)]:
        paths[name] = [start, point((*start[:2], 3 * UNIT))]
    return paths


def check_routes(model: Model, routes: dict) -> dict:
    """Require strict whole-segment clearance and a single crossing of the intended band."""
    records = {}
    for name, path in routes.items():
        proof = measure(model, path)
        if not proof['clear']:
            raise ArithmeticError('The path does not clear every expanded atom')
        record = {k: proof[k] for k in ('points_nm', 'capacity_nm')}
        if name in ('left', 'right'):
            if path[0][:2] != path[-1][:2] or path[-1][2] != 3 * UNIT or len(path) != 2:
                raise ArithmeticError('Expected a direct exit on one side')
        else:
            (crossing,) = [p for p in path if p[0] == 0]
            if (
                path[0] != routes['left'][0]
                or path[-1] != routes['right'][0]
                or any(a[0] > b[0] for a, b in zip(path, path[1:]))
                or (name == 'upper' and crossing[2] <= max(HEIGHTS))
                or (name == 'north' and crossing[1] <= 0)
                or (name == 'south' and crossing[1] >= 0)
            ):
                raise ArithmeticError('A crossing changed its side or endpoints')
            for cap in HEIGHTS:
                available = name in low_passes(model, cap)
                if (max(p[2] for p in path) <= cap) != available or (
                    crossing[2] <= cap
                ) != available:
                    raise ArithmeticError('Route does not witness the predicted band')
            record['crossing_nm'] = list(map(str, crossing))
        records[name] = record
    return records


def _check_windows(points, locations):
    for name, (p, expected) in points.items():
        hit = locations[name]
        origin = locations['left' if p[0] < 0 else 'right']
        if hit['free'] != expected or (expected and hit['region'] != origin['region']):
            raise ArithmeticError('An original side window changed fit or owner')


def sectors(model: Model, cap: F, routes: dict) -> dict:
    """Certify each half independently so a window cannot require a return crossing."""
    assert isinstance(model.domain, Box)
    lo, hi = model.domain.lower, model.domain.upper
    result = {}
    for side, a, b in [('left', lo[0], F(0)), ('right', F(0), hi[0])]:
        sites = {
            k: p for k, (p, ok) in windows(model, cap).items() if ok and a <= p[0] <= b
        }
        for band, z0, z1, anchors in [
            ('low', lo[2], cap, dict(sites, start=routes[side][0])),
            ('high', cap, hi[2], dict(roof=routes[side][-1])),
        ]:
            domain = Box(point((a, lo[1], z0)), point((b, hi[1], z1)))
            row, _ = _measure_with_context(
                replace(model, domain=domain), anchors, REQUEST
            )
            if row['regions'] != 1 or not all(
                v['free'] for v in row['locations'].values()
            ):
                raise ArithmeticError('Unexpected sector split or unreachable window')
            row['physical_exit_witnesses'] = sorted(set(anchors) - {'start'})
            result[f'{band}_{side}'] = row
    return result


def reference(case: str) -> dict:
    """Check exact geometry and retain bounded volumes before consulting Topography."""
    base._read('pass_restrictions_protocol.md', PROTOCOL)
    model, _, _ = sweep.fixture(case)
    assert isinstance(model.domain, Box)
    routes = paths(case)
    proofs = check_routes(model, routes)
    origins = {k: routes[k][0] for k in ('left', 'right')}
    anchors = dict(
        origins, roof_left=routes['left'][-1], roof_right=routes['right'][-1]
    )
    samples = {}
    for i, cap in enumerate(HEIGHTS):
        samples.update({f'{i}-{k}': v for k, v in windows(model, cap).items()})
    anchors.update({k: p for k, (p, _) in samples.items()})
    full, _ = _measure_with_context(model, anchors, REQUEST)
    if (full['regions'], full['openings']) != (1, 1):
        raise ArithmeticError('The original domain needs one physical opening')
    _check_windows(samples, full['locations'])
    for key, value in full['locations'].items():
        if (value['opening'] is not None) != (value['free'] and key not in origins):
            raise ArithmeticError('Physical opening incidence changed')
    layers = []
    for cap in HEIGHTS:
        domain = Box(model.domain.lower, point((*model.domain.upper[:2], cap)))
        sites = windows(model, cap)
        points = {k: p for k, (p, _) in sites.items()}
        clipped, _ = _measure_with_context(
            replace(model, domain=domain), {**origins, **points}, REQUEST
        )
        hits = clipped['locations']
        gaps = low_passes(model, cap)
        owners = {hits[side]['region'] for side in origins}
        if (
            None in owners
            or len(owners) != clipped['regions']
            or len(owners) != (1 if gaps else 2)
        ):
            raise ArithmeticError(
                'Gap count and independent capped membership disagree'
            )
        _check_windows(sites, hits)
        pieces = sectors(model, cap, routes)
        exits = [
            key
            for name in ('low_left', 'low_right')
            for key in pieces[name]['physical_exit_witnesses']
        ]
        if sorted(exits) != sorted(k for k, (_, ok) in sites.items() if ok):
            raise ArithmeticError(
                'The lower halves must account for every side window once'
            )
        # An artificial ceiling can join boundary pieces in the clipped model.
        # Only the previous full-domain query can name a physical opening.
        layers.append(
            dict(
                cap_nm=str(cap),
                low_passes=gaps,
                windows_nm={k: list(map(str, p)) for k, (p, ok) in sites.items() if ok},
                clipped=clipped,
                sectors=pieces,
            )
        )
    return dict(
        schema='topomt.benchlab.pass-restriction-reference/1',
        case=case,
        protocol_sha256=PROTOCOL,
        source_sha256=model.source_sha256,
        routes=proofs,
        full=full,
        layers=layers,
    )


DIGESTS = {
    'symmetric': '4c476e472c52efba48bfc5e5f4bad235c8e47531d2343cdbd40de80d2bdf324e',
    'asymmetric': '88c02e0dd6ee542c7d8b409988290f6377a95210752eaf97b378d647781e04f3',
}


def read(case: str) -> dict:
    """Receive the frozen reference for exactly this model and restriction protocol."""
    base._read('pass_restrictions_protocol.md', PROTOCOL)
    record = json.loads(
        gzip.decompress(
            base._read(f'{case}_restrictions_reference_v1.json.gz', DIGESTS[case])
        )
    )
    if (
        record['protocol_sha256'] != PROTOCOL
        or record['case'] != case
        or record['full']['model_sha256'] != sweep.fixture(case)[0].digest
    ):
        raise ValueError('Mismatch between the reference and the study inputs')
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=sweep.CASES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, reference(args.case))
