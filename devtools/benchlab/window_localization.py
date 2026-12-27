"""Bound section minima along the supplied straight part of a chamber arm."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import paired_apertures, window_scales, window_transition
from devtools.benchlab.chamber_boundary_area import area_bounds_over_slab
from devtools.benchlab.chamber_boundary_sections import _nearby, _rectangle
from devtools.benchlab.chamber_minimum_refinement import _windows
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.nonaxial_window_selection import STEP, Interval
from devtools.reference_validator.model import Model

PROTOCOL_PATH = paired_apertures.CASE / 'window_localization_protocol.md'
PROTOCOL = 'f4a3167b5ab8721a9a084907cf60b24b0ec37fe9392b8027a2f7d6b70c2763d1'
HALF = F(1, 8)
BISECTIONS = 6
PHASES = (F(), F(1, 2), F(1, 3))


def _arc(source: Model, slab: Interval, bracket: Interval) -> tuple[F, dict] | None:
    """Prove strict loss of excluded area away from a common atom plane."""
    corners = tuple(v for x in slab for v in _rectangle(0, x, HALF, HALF))
    active = _nearby(source, corners, source.probe)
    planes = {atom.center[0] for atom in active}
    if len(planes) != 1:
        return None
    (x,) = planes
    if not bracket[0] < x < bracket[1]:
        return None
    # Each disk that can affect the slab is largest at x. One boundary
    # point strictly inside the square and clear of the other balls
    # witnesses a positive patch gained at every other section in the slab.
    for atom in active:
        r = atom.radius + source.probe
        if not r:
            continue
        for dy, dz in ((r, 0), (-r, 0), (0, r), (0, -r)):
            y, z = atom.center[1] + dy, atom.center[2] + dz
            if max(abs(y), abs(z)) >= HALF:
                continue
            if all(
                (x - other.center[0]) ** 2
                + (y - other.center[1]) ** 2
                + (z - other.center[2]) ** 2
                > (other.radius + source.probe) ** 2
                for other in source.atoms
                if other.source_id != atom.source_id
            ):
                return x, dict(
                    source_id=atom.source_id, point_nm=list(map(str, (x, y, z)))
                )
    return None


def _union(slabs: list[Interval]) -> list[Interval]:
    merged: list[Interval] = []
    for a, b in sorted(slabs):
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged


def localize(source: Model, bracket: Interval) -> dict:
    """Cover every global section minimum inside one closed axial interval."""
    left, right = bracket
    if left >= right:
        raise ValueError('Expected a positive axial interval')
    middle = (left + right) / 2
    best = area_bounds_over_slab(source, 0, (middle, middle), HALF)[1]
    work = [(bracket, 0)]
    retained: list[tuple[Interval, Interval]] = []
    proofs: dict[F, dict] = {}
    visited = 0
    while work:
        slab, depth = work.pop()
        visited += 1
        low, high = area_bounds_over_slab(source, 0, slab, HALF)
        if low > best:
            continue
        best = min(best, high)
        a, b = slab
        proof = _arc(source, slab, bracket)
        if proof is not None:
            x, witness = proof
            # The comparison plane may lie in another part of the
            # bracket. In that case this whole slab is dominated.
            if a <= x <= b and x not in proofs:
                bounds = area_bounds_over_slab(source, 0, (x, x), HALF)
                proofs[x] = witness
                retained.append(((x, x), bounds))
                best = min(best, bounds[1])
        elif depth == BISECTIONS or low == high:
            retained.append((slab, (low, high)))
        else:
            mid = (a + b) / 2
            work.extend([((mid, b), depth + 1), ((a, mid), depth + 1)])
    spans = _union([span for span, bounds in retained if bounds[0] <= best])
    if not spans:
        raise ArithmeticError('All possible minima were discarded')
    exact = len(spans) == 1 and spans[0][0] == spans[0][1]
    position = spans[0][0] if exact else None
    return dict(
        bracket_nm=list(map(str, bracket)),
        possible_nm=[list(map(str, span)) for span in spans],
        area_nm2=[str(min(bounds[0] for _, bounds in retained)), str(best)],
        position_nm=str(position) if position is not None else None,
        witness=proofs[position] if position is not None else None,
        slabs=visited,
    )


def stations(start: F, end: F, phase: F) -> list[F]:
    """Keep both limits of the trimmed path for every offset of the grid."""
    if start >= end or not 0 <= phase < 1:
        raise ValueError('Expected an increasing interval and a phase in [0, 1)')
    x = start + (phase or 1) * STEP
    samples = [start]
    while x < end:
        samples.append(x)
        x += STEP
    return [*samples, end]


def dividers(x: list[F], bounds: list[Interval]) -> list[F]:
    """Partition at strictly separated peaks or midpoints of high pairs."""
    peaks = _windows([(-hi, -lo) for lo, hi in bounds])
    return [x[0], *((x[i + 1] + x[j - 1]) / 2 for i, j in peaks), x[-1]]


def locate_arm(source: Model, end: F, phase: F) -> list[dict]:
    """Search every bracket without supplying window positions or sleeve scores."""
    diameter = 2 * source.probe
    x = stations(diameter, end - diameter, phase)
    areas = [area_bounds_over_slab(source, 0, (p, p), HALF) for p in x]
    return [localize(source, span) for span in pairwise(dividers(x, areas))]


def _arms() -> dict[str, tuple[Model, F]]:
    if sha256(PROTOCOL_PATH.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed interval localization protocol')
    arms = {}
    for build in (
        paired_apertures.geometry,
        window_scales.holdouts,
        window_transition.holdouts,
    ):
        models, paths = build()
        for name, model in models.items():
            arms[name] = (model, paths['turned'][1][0])
    return arms


def predict() -> dict:
    """Freeze the positions separately from the earlier decisions."""
    cases = {
        name: dict(
            source_sha256=model.digest,
            phases={str(phase): locate_arm(model, end, phase) for phase in PHASES},
        )
        for name, (model, end) in _arms().items()
    }
    return dict(
        schema='topomt.benchlab.window-localization/1',
        protocol_sha256=PROTOCOL,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new output path for the location record')
    _write(args.output, predict())
