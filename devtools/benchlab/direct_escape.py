"""Compare inexpensive signed escape tests with exact geometry at fixed stations."""

import argparse
from collections.abc import Iterator
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import lcm
from pathlib import Path
from statistics import median
from timeit import repeat

import numpy as np

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab import square_window_reference as prism
from devtools.benchlab import u_departure_reference as departure
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from topomt._ackredit import attributed

PLAN = local.ROOT / 'devguide/DFND/direct_escape_protocol.md'
PROTOCOL = 'a05c8d5f3ca95f7c6bed1e35b0342200cebdc64984749fd3370f466fc3d2e71b'
RAYS = ('+00', '-00', '0+0', '0-0', '00+', '00-')
OCTANTS = tuple(map(''.join, product('+-', repeat=3)))


def prism_points() -> list[tuple]:
    """Return the fifteen interior half-layer stations in nm."""
    return [point([0, 0, F(3 * k, 32)]) for k in range(1, 16)]


def controls() -> Iterator[tuple[str, Model, list[tuple]]]:
    """Receive each fixed model and its prescribed stations."""
    for case in local.CASES:
        for probe in local.PROTOCOL[case]['probes_A']:
            model = local.model_for(case, probe)
            if case in (local.TUBE, local.GROOVE):
                path = local.tube_path(model) if case == local.TUBE else []
                starts = local.station_positions(case, path)
            else:
                starts = [point([F('-0.1')] * 3)]
                for axis in range(3):
                    for pair in product((-2.75, 0.75), repeat=2):
                        for s in (-7.25, -5.75, -5.4):
                            coords = list(map(local.nm, pair))
                            coords.insert(axis, local.nm(s))
                            starts.append(point(coords))
            yield f'{case}/{probe}', model, starts
    for variant in prism.VARIANTS:
        yield variant, prism.model(variant), prism_points()
    yield (
        'window',
        departure.base.model('window'),
        [p for p, m in departure.stations().values() if not m],
    )


def _arrays(model, starts):
    centers = np.asarray([a.center for a in model.atoms], dtype=float)
    radii = np.asarray([a.radius + model.probe for a in model.atoms], dtype=float)
    return np.asarray(starts, dtype=float), centers, radii


def _screen(starts, centers, radii):
    # Reuse the three squared offsets for each sign across all 14 tests.
    delta = centers.T[:, None, :] - starts.T[:, :, None]
    squared = delta**2
    costs = {
        '0': squared,
        '+': np.where(delta < 0, squared, 0),
        '-': np.where(delta > 0, squared, 0),
    }
    r2 = radii**2
    return np.stack(
        [
            np.all(costs[s[0]][0] + costs[s[1]][1] + costs[s[2]][2] > r2, axis=1)
            for s in RAYS + OCTANTS
        ],
        axis=1,
    )


def _exact(model, starts):
    # One common integer grid preserves all received rational coordinates.
    planes = domain_planes(model)
    values = [(*a.center, a.radius + model.probe) for a in model.atoms]
    scale = lcm(*(x.denominator for row in values + starts for x in row))
    balls = [tuple(int(x * scale) for x in row) for row in values]
    for p in starts:
        if any(
            sum(x * y for x, y in zip(p, h[:3], strict=True)) >= h[3] for h in planes
        ):
            raise ValueError('Station must be strictly inside the hull')
        q = [int(x * scale) for x in p]
        clear = set(RAYS + OCTANTS)
        for x, y, z, r in balls:
            offset = (x - q[0], y - q[1], z - q[2])
            d2 = sum(t * t for t in offset)
            if d2 <= r * r:
                raise ValueError('Station has no strict clearance')
            # Project the center onto each closed set. Only allowed
            # displacements can reduce its squared distance from the start.
            toward = [('+' if t > 0 else '-', t * t) for t in offset]
            clear = {
                s
                for s in clear
                if sum(
                    v for sign, (side, v) in zip(s, toward, strict=True) if sign == side
                )
                < d2 - r * r
            }
        yield clear


def check(model: Model, starts: list[tuple]) -> list[dict]:
    """Return only observations reproduced exactly on this fixed model."""
    rows = []
    numerical = _screen(*_arrays(model, starts))
    for p, flags, passed in zip(starts, numerical, _exact(model, starts), strict=True):
        if {
            name for name, ok in zip(RAYS + OCTANTS, flags, strict=True) if ok
        } != passed:
            raise ArithmeticError('Floating point and exact directional tests differ')
        rows.append(
            dict(
                point_nm=list(map(str, p)),
                rays=sorted(passed.intersection(RAYS)),
                octants=sorted(passed.intersection(OCTANTS)),
            )
        )
    return rows


@attributed('geometry', route='benchlab', retain=False)
def survey() -> dict:
    """Replay fixed observations and print separate warm timings in microseconds."""
    if sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed direct escape protocol')
    runs = {}
    for name, model, starts in controls():
        rows = check(model, starts)
        runs[name] = dict(model_sha256=model.digest, rows=rows)
        arrays = _arrays(model, starts)
        _screen(*arrays)
        seconds = median(repeat(lambda: _screen(*arrays), repeat=9, number=10)) / 10
        print(name, len(model.atoms), len(rows), round(1e6 * seconds, 2))
    return dict(
        schema='topomt.benchlab.direct-escape/1', protocol_sha256=PROTOCOL, runs=runs
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new destination')
    _write(args.output, survey())
