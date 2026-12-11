"""Enclose axial clearance minima without assuming a smooth or single minimum."""

import argparse
import json
from collections.abc import Callable
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.adjacent_chamber_necks import CASE as ADJACENT_CASE
from devtools.benchlab.adjacent_chamber_necks import INPUT as ADJACENT_INPUT
from devtools.benchlab.adjacent_chamber_necks import _tied_minima, adjacent_model
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    RADIUS_WIDTH,
    _fits,
    _radius_bracket,
    _rectangle,
    profile,
    serial_model,
)
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Box, Model, point

CASE = ADJACENT_CASE.parent / 'chamber_with_shifted_neck_plane'
INPUT = '8f19e5041390f4942561bb91d4c5d2b9084d8d91cfa535833b896d90f23e7719'
PROTOCOL = '7df6a8c7a3ce7c65ee57a3f8062613986975f9519d26d6a4a284e411f13e122e'
ARCHIVE = '795cbf01d103a927140e97c7c02e22a8f993f62c64f0104e52642eec4618a663'
MAX_DEPTH = 8
Interval = tuple[Fraction, Fraction]


def config() -> dict:
    """Read the geometry and protocol frozen before the local refinement."""
    raw = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(raw)
    if sha256(raw).hexdigest() != INPUT or cfg['parent_input_sha256'] != ADJACENT_INPUT:
        raise ValueError('The shifted-plane input changed')
    if (
        sha256((ADJACENT_CASE / 'refinement_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The refinement protocol changed')
    return cfg


def shifted_model(h: Fraction) -> Model:
    """Translate only the first east layer while retaining the box hull and IDs."""
    cfg = config()
    source = adjacent_model()
    plane = h * cfg['east_plane_lattice']
    shift = Fraction(cfg['east_shift_nm'])
    layer = [a for a in source.atoms if a.center[0] == plane]
    if (
        len(layer) < 4
        or not isinstance(source.domain, Box)
        or plane + shift >= source.domain.upper[0]
    ):
        raise ValueError('The translated neck needs an interior, populated plane')
    return replace(
        source,
        source_sha256=INPUT,
        atoms=tuple(
            replace(a, center=point((plane + shift, a.center[1], a.center[2])))
            if a.center[0] == plane
            else a
            for a in source.atoms
        ),
    )


def swept_fit(
    source: Model, axis: int, slab: Interval, half: Fraction, radius: Fraction
) -> bool:
    """Test whether one lateral point admits the probe for the entire slab."""
    a, b = slab
    projected = []
    zero = Fraction()
    for atom in source.atoms:
        xyz = list(atom.center)
        axial = max(a - xyz[axis], xyz[axis] - b, zero)
        lateral = sum(
            max(abs(v) - half, zero) ** 2 for i, v in enumerate(xyz) if i != axis
        )
        if axial**2 + lateral > (atom.radius + radius) ** 2:
            continue
        xyz[axis] = axial
        projected.append(replace(atom, center=point(xyz)))
    return _fits(_rectangle(axis, Fraction(), half, half), tuple(projected), radius)


def _retain_intervals(
    slabs: list[Interval], excludes: Callable[[Fraction, Fraction], bool]
) -> list[Interval]:
    return [(a, b) for a, b in slabs if not excludes(a, b)]


def _windows(bounds: list[Interval]) -> list[tuple[int, int]]:
    singles = [
        (i - 1, i + 1)
        for i in range(1, len(bounds) - 1)
        if bounds[i][1] < min(bounds[i - 1][0], bounds[i + 1][0])
    ]
    pairs = [(i - 1, j + 1) for i, j in _tied_minima(bounds)]
    return sorted(singles + pairs)


def _refine(
    source: Model, name: str, h: Fraction, x: list[Fraction], upper: Fraction
) -> dict:
    axis, sign = DIRECTIONS[name]

    def fits(a: Fraction, b: Fraction, r: Fraction) -> bool:
        slab = (a, b) if sign > 0 else (-b, -a)
        return swept_fit(source, axis, slab, h / 2, r)

    slabs = list(zip(x[:-1], x[1:], strict=True))
    history = []
    new_samples = 0
    for depth in range(MAX_DEPTH + 1):
        slabs = _retain_intervals(slabs, lambda a, b: fits(a, b, upper))
        if not slabs:
            raise ArithmeticError(
                'An upper sample bound must leave at least one viable interval'
            )
        lo, hi = slabs[0][0], slabs[-1][1]
        history.append(
            dict(
                enclosure_nm=[str(lo), str(hi)],
                upper_radius_nm=str(upper),
                retained=len(slabs),
            )
        )
        if hi - lo <= h / 64 or depth == MAX_DEPTH:
            break
        children: list[Interval] = []
        for a, b in slabs:
            mid = (a + b) / 2
            children.extend(((a, mid), (mid, b)))
            new_samples += 1
            trial = upper - RADIUS_WIDTH
            if trial > source.probe and not fits(mid, mid, trial):
                bracket = _radius_bracket(
                    source, _rectangle(axis, sign * mid, h / 2, h / 2)
                )
                upper = min(trial, bracket[1]) if bracket is not None else trial
        slabs = children
    return dict(
        flanks_nm=[str(x[0]), str(x[-1])],
        status='resolved_width' if hi - lo <= h / 64 else 'bounded_budget',
        enclosures_nm=[list(map(str, ab)) for ab in slabs],
        history=history,
        new_samples=new_samples,
    )


def _measure_grid(source: Model, h: Fraction, arms: dict) -> dict:
    rows: dict = {}
    for arm, sample in arms.items():
        stations = [Fraction(v['distance_nm']) for v in sample['samples']]
        if any(s['radius_nm'] is None for s in sample['samples']):
            rows[arm] = dict(status='unresolved_input', minima=[])
            continue
        bounds = [
            (Fraction(s['radius_nm'][0]), Fraction(s['radius_nm'][1]))
            for s in sample['samples']
        ]
        refined = [
            _refine(
                source,
                arm,
                h,
                stations[a : b + 1],
                min(hi for _, hi in bounds[a : b + 1]),
            )
            for a, b in _windows(bounds)
        ]
        rows[arm] = dict(
            status='measured' if refined else 'no_bounded_minimum', minima=refined
        )
    return rows


def predict(*, pilot: bool = False) -> dict:
    """Refine the frozen station scans and the reserved shifted plane."""
    config()
    frozen = _read(ADJACENT_CASE / 'predictions_v1.json.gz', ARCHIVE)
    h = 8 * Fraction(frozen['spacing_nm'])
    cases = {}
    for name, source in (
        ('serial', serial_model()),
        ('adjacent', adjacent_model()),
        ('shifted', shifted_model(h)),
    ):
        if name == 'shifted':
            profiles = {
                tag: profile(source, h, phase=Fraction(tag))
                for tag in frozen['cases']['adjacent']['phases']
            }
        else:
            prior = frozen['cases'][name]
            if source.digest != prior['model_sha256']:
                raise ValueError('The refinement must reuse the frozen input model')
            profiles = prior['phases']
        if pilot:
            return _measure_grid(source, h, {'east': profiles['1/2']['east']})
        cases[name] = dict(
            model_sha256=source.digest,
            phases={
                tag: _measure_grid(source, h, arms) for tag, arms in profiles.items()
            },
        )
    return dict(
        schema='topomt.benchlab.clearance-minimum-refinement/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        source_scan_sha256=ARCHIVE,
        target_width_nm=str(h / 64),
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument('--pilot', action='store_true')
    modes.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(
                shifted_model(Fraction(1, 4)).to_record(), indent=1, sort_keys=True
            )
            + '\n'
        )
    else:
        _write(args.output, predict(pilot=args.pilot))
