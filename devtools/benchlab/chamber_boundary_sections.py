"""Study axial chamber separators using exact all-atom section decisions."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.four_window_chamber_reference import CASE as PARENT_CASE
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import INPUT as NECK_INPUT
from devtools.benchlab.neck_control_predictions import model as neck_model
from devtools.benchlab.tetrahedron_connectivity import (
    Point,
    _boundary_count,
    _power,
)
from devtools.benchlab.two_offset_windows import model as offset_model
from devtools.reference_validator.model import Atom, Box, Model, point

CASE = PARENT_CASE.parent / 'chamber_with_serial_necks'
INPUT = '56d0ca2572941b3397418d2177a2535b1d20e7a73f339648ab1f15066ca48340'
PROTOCOL = '4f07619df7ed50e7a373b7f4d185b1150448b4db29dc30b3285cd032cc93a987'
DIRECTIONS = {'east': (0, 1), 'west': (0, -1), 'north': (1, 1), 'south': (1, -1)}
RADIUS_WIDTH = Fraction(1, 2**18)
RADIUS_LIMIT = Fraction(5, 16)


def config() -> dict:
    """Receive the reserved geometry and the predeclared comparison."""
    recipe = (CASE / 'input_v1.json').read_bytes()
    cfg = json.loads(recipe)
    if sha256(recipe).hexdigest() != INPUT or cfg['parent_input_sha256'] != NECK_INPUT:
        raise ValueError('The reserved input differs from its registration')
    if sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The axial section protocol changed')
    return cfg


def serial_model() -> Model:
    """Enlarge only the distal east aperture atoms, retaining the parent IDs."""
    cfg = config()
    h = Fraction(cfg['spacing_nm'])
    base = neck_model(cfg['parent_state'], float(Fraction(cfg['probe_nm'])))
    sites = {point([v * h for v in p]) for p in cfg['distal_east_sites_lattice']}
    if not sites <= {a.center for a in base.atoms}:
        raise ValueError('The distal aperture is missing source atoms')
    radius = Fraction(cfg['distal_east_atom_radius_nm'])
    return replace(
        base,
        atoms=tuple(
            replace(a, radius=radius) if a.center in sites else a for a in base.atoms
        ),
        source_sha256=INPUT,
    )


def _rectangle(
    axis: int, station: Fraction, half_a: Fraction, half_b: Fraction
) -> tuple[Point, ...]:
    corners = []
    for a, b in (
        (-half_a, -half_b),
        (half_a, -half_b),
        (half_a, half_b),
        (-half_a, half_b),
    ):
        coords = [a, b]
        coords.insert(axis, station)
        corners.append(point(coords))
    return tuple(corners)


def _nearby(source: Model, section: tuple[Point, ...], r: Fraction) -> tuple[Atom, ...]:
    bounds = [(min(v), max(v)) for v in zip(*section)]
    # A ball disjoint from the closed rectangle cannot change strict access.
    return tuple(
        atom
        for atom in source.atoms
        if sum(max(lo - u, u - hi, 0) ** 2 for u, (lo, hi) in zip(atom.center, bounds))
        <= (atom.radius + r) ** 2
    )


def _fits(section: tuple[Point, ...], atoms: tuple[Atom, ...], probe: Fraction) -> bool:
    if any(all(_power(p, a, probe) > 0 for a in atoms) for p in section):
        return True
    return _boundary_count([section], atoms, probe) > 0


def section_fits(source: Model, section: tuple[Point, ...]) -> bool:
    """Test for a strictly free point in an axis-aligned rectangle in the domain."""
    return _fits(section, _nearby(source, section, source.probe), source.probe)


def _radius_bracket(
    source: Model, section: tuple[Point, ...]
) -> tuple[Fraction, Fraction] | None:
    lo, hi = source.probe, RADIUS_LIMIT
    atoms = _nearby(source, section, hi)
    if not _fits(section, atoms, lo) or _fits(section, atoms, hi):
        return None
    while hi - lo > RADIUS_WIDTH:
        mid = (lo + hi) / 2
        if _fits(section, atoms, mid):
            lo = mid
        else:
            hi = mid
    return lo, hi


def _minima(
    stations: list[Fraction], values: list[tuple[Fraction, Fraction]]
) -> tuple[Fraction | None, list[Fraction]]:
    first = next(
        (
            stations[i]
            for i in range(1, len(stations) - 1)
            if values[i][1] < min(values[i - 1][0], values[i + 1][0])
        ),
        None,
    )
    best_upper = min(hi for _, hi in values)
    return first, [
        s for s, (lo, _) in zip(stations, values, strict=True) if lo <= best_upper
    ]


def _stations(end: Fraction, step: Fraction, phase: Fraction) -> list[Fraction]:
    if not 0 <= phase < 1:
        raise ValueError('Station phase must be in [0, 1)')
    return [step * (i + phase) for i in range(4, int(end / step))]


def profile(source: Model, h: Fraction, *, phase: Fraction = Fraction()) -> dict:
    """Apply the registered rules without reading the physical target planes."""
    if not isinstance(source.domain, Box):
        raise ValueError('This axial study requires a box hull')
    result = {}
    for name, (axis, sign) in DIRECTIONS.items():
        end = source.domain.upper[axis] if sign == 1 else -source.domain.lower[axis]
        step = h / 8
        stations = _stations(end, step, phase)
        brackets = [
            _radius_bracket(source, _rectangle(axis, sign * s, h / 2, h / 2))
            for s in stations
        ]
        row: dict = dict(
            samples=[
                dict(
                    distance_nm=str(s),
                    radius_nm=list(map(str, bounds)) if bounds else None,
                )
                for s, bounds in zip(stations, brackets, strict=True)
            ]
        )
        if any(v is None for v in brackets):
            result[name] = dict(row, status='unresolved_radius')
            continue
        first, best = _minima(stations, [v for v in brackets if v is not None])
        result[name] = dict(
            row,
            status='measured',
            proximal_nm=str(first) if first is not None else None,
            global_candidates_nm=list(map(str, best)),
        )
    return result


def predictions() -> dict:
    """Replay the known cases and apply the frozen rule to the reserved one."""
    cfg = config()
    probe = Fraction(cfg['probe_nm'])
    models = {
        'long_arm': neck_model('long_arm', float(probe)),
        'moved_neck': neck_model('moved_neck', float(probe)),
        'two_offset_windows': offset_model(float(probe)),
        'serial_necks': serial_model(),
    }
    return dict(
        schema='topomt.benchlab.chamber-boundary.sections/1',
        input_sha256=INPUT,
        protocol_sha256=PROTOCOL,
        probe_nm=str(probe),
        cases={
            name: dict(
                model_sha256=source.digest,
                arms=profile(source, Fraction(cfg['spacing_nm'])),
            )
            for name, source in models.items()
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--model', action='store_true')
    args = parser.parse_args()
    if args.model:
        args.output.write_text(
            json.dumps(serial_model().to_record(), indent=1, sort_keys=True) + '\n'
        )
    else:
        _write(args.output, predictions())
