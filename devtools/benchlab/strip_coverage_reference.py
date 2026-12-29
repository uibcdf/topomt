"""Bound free aperture and interior shares independently of triangulation."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.folded_course_transfer import ROOT
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.partly_covered_groove import _box_margin
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free

PROTOCOL = '963ce05c119129da73df845bce61fdf53f5aa6a2d400c0c6dd24f3c07b4bae25'
SOURCE = '8a7b2f13303bf88aec9f000f90b4a79bebc9ba32cd5be64eba31b547a5226b61'
P, R = controls.PITCH, controls.RADIUS
CASES = ('wide', 'narrow', 'compact')
SCALE = 1 << 20
LIMIT = F(1, 500)
Bounds = tuple[F, F]


def check_geometry(model: Model, end: int, bank: int) -> None:
    """Check the complete lattice used in the connectedness and distance proofs."""
    extent = 4 if end == 2 else 7
    if (end, bank) not in ((6, 3), (6, 2), (2, 2)) or model.domain != Box(
        point((-extent * P, -4 * P, 0)), point((extent * P, 4 * P, 5 * P))
    ):
        raise ValueError('Unexpected hull or cut')
    sites = {
        (i * P, j * P, k * P)
        for i, j, k in product(range(-extent, extent + 1), range(-4, 5), range(6))
        if abs(i) >= end or abs(j) >= bank or k <= 1
    }
    if (
        len(sites) != len(model.atoms)
        or any(a.center not in sites or a.radius != R for a in model.atoms)
        or len({a.center for a in model.atoms}) != len(sites)
    ):
        raise ValueError('The complete sheets and empty cut must agree with the model')
    # Distances in pitch units. A 3/4 layer is blocked. At 9/8 the
    # nearest plane is clear. An end witness has squared clearance 5/4.
    if not F(17, 16) < ((R + model.probe) / P) ** 2 < F(5, 4):
        raise ValueError('The probe is outside the wall proof')


def root_floor(values: np.ndarray) -> np.ndarray:
    """Check integer square roots. Treat a negative radicand as no exclusion."""
    nonnegative = np.maximum(values, 0)
    roots = np.sqrt(nonnegative).astype(np.int64)
    if np.any(roots**2 > nonnegative) or np.any((roots + 1) ** 2 <= nonnegative):
        raise ArithmeticError('Unverified integer square root')
    return roots


def free_length(stop: np.ndarray, gap: np.ndarray) -> np.ndarray:
    """Measure [0,stop] after excluding the gap on both sides of every site."""
    whole, last = np.divmod(stop, SCALE)
    period = np.maximum(0, SCALE - 2 * gap)
    return whole * period + np.clip(last - gap, 0, period)


def line_bounds(end: int, radius2: int, y: tuple, z: tuple) -> tuple:
    """Enclose each x line by a stopping position and a periodic exclusion."""

    # Each tuple bounds the distance to its wall, then to the nearest
    # lattice plane. One tick covers rounding of a positive square root.
    def edge(dy, dz, t, u, inner):
        cap = radius2 - dy**2 - dz**2
        gap = radius2 - np.minimum(t**2 + dz**2, u**2 + dy**2)
        return (
            end * SCALE - root_floor(cap) - inner,
            root_floor(gap) + (inner & (gap >= 0)),
        )

    t0, t1, dy0, dy1 = y
    u0, u1, dz0, dz1 = z
    return edge(dy0, dz0, t0, u0, True), edge(dy1, dz1, t1, u1, False)


def _cells(n: int, extent: int):
    # Below half a pitch every point is blocked. Beyond 1.5 pitches
    # the wall cannot touch the probe and each half period repeats.
    lo = np.arange(n // 2, 2 * n, dtype=np.int64) * (SCALE // n)
    hi = lo + SCALE // n
    a, b = (abs((x + SCALE // 2) % SCALE - SCALE // 2) for x in (lo, hi))
    weights = np.where(lo >= 3 * SCALE // 2, 2 * extent - 3, 1)
    return (lo, hi, np.minimum(a, b), np.maximum(a, b)), weights


def measure(
    end: int, bank: int, probe: F, spans: tuple[F, ...], dimension: int, n: int
) -> list[Bounds]:
    """Integrate the whole free measure and selected symmetric slabs in nm."""
    if dimension not in (2, 3) or not 2 <= n <= 4096 or SCALE % n:
        raise ValueError('Use a dyadic grid through 4096 in dimension two or three')
    if (end, bank) not in ((6, 3), (6, 2), (2, 2)) or probe not in controls.PROBES:
        raise ValueError('Unsupported dimensions or probe')
    if any(not 0 < a < end * P for a in spans):
        raise ValueError('Span leaves the cut')
    # All transverse endpoints are integral ticks. Subtracting their
    # squared distances commutes with rounding the squared radius down.
    radius2 = int(((R + probe) * SCALE / P) ** 2)
    widths = [F(end * SCALE), *(a * SCALE / P for a in spans)]
    y, wy = _cells(n, bank)
    z, wz = _cells(n, 4)
    if dimension == 2:
        roof = np.array([4 * SCALE], dtype=np.int64)
        z, wz = (roof, roof, 0 * roof, 0 * roof), np.ones(1, dtype=np.int64)
    sums = [[0, 0] for _ in widths]
    # A block has at most 64 * 6144 samples. The largest weighted
    # length is 15 * 6 * SCALE ticks, well within int64 even in sum.
    for start in range(0, len(wz), 64):
        sl = slice(start, start + 64)
        block = tuple(v[sl, None] for v in z)
        weights = wy * wz[sl, None]
        for side, (stop, gap) in enumerate(line_bounds(end, radius2, y, block)):
            for pair, width in zip(sums, widths, strict=True):
                limit = int(width) + side
                lengths = free_length(np.minimum(stop, limit), gap)
                pair[side] += int((weights * lengths).sum())
    unit = 4 * P**dimension / (SCALE * n ** (dimension - 1))
    return [(lo * unit, hi * unit) for lo, hi in sums]


def inputs() -> dict:
    """Read only the original measured strip evidence for the reserved cases."""
    if (
        sha256((ROOT / 'strip_coverage_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed coverage protocol')
    archive = _read(ROOT / 'controls_v1.json.gz', SOURCE)
    return {k: archive['models'][k] for k in CASES}


def _pair(bounds):
    return list(map(str, bounds))


def _partition(total: Bounds, slab: Bounds, core: F) -> dict:
    a, b = total
    c, d = slab
    if not 0 < core <= c <= d < a <= b:
        raise ArithmeticError('Insufficient separation of the three contributions')
    return dict(
        core=str(core),
        slab=_pair(slab),
        each_end=_pair(((a - d) / 2, (b - c) / 2)),
        core_fraction=_pair((core / b, core / a)),
        slab_fraction=_pair((c / b, d / a)),
        residual_fraction=_pair(((c - core) / b, (d - core) / a)),
        ends_fraction=_pair((1 - d / a, 1 - c / b)),
    )


def _budget(end, bank, probe, halves, cores, dimension):
    for n in (256, 512, 1024, 2048, 4096):
        total, *slabs = measure(end, bank, probe, halves, dimension, n)
        result = {}
        for key, box, slab in zip(('original', 'extended'), cores, slabs, strict=True):
            sides = [b - a for a, b in zip(box.lower, box.upper, strict=True)]
            value = sides[0] * sides[1] * sides[2] ** (dimension - 2)
            result[key] = _partition(total, slab, value)
        if all(
            F(v[1]) - F(v[0]) <= LIMIT
            for entry in result.values()
            for k, v in entry.items()
            if k.endswith('_fraction')
        ):
            return dict(total=_pair(total), subdivisions_per_pitch=n, **result)
    raise ArithmeticError('Coverage uncertainty exceeds the declared budget')


def reference_cut(name: str, probe: F, source: dict) -> dict:
    """Prove the rectangular core and reserve witnesses in both end caps."""
    base, bank, strips = controls.fixture(name)
    model = replace(base, probe=probe)
    if (
        name not in CASES
        or model.digest != source['model_sha256']
        or F(source['probe_nm']) != probe
    ):
        raise ValueError('The control differs from the archived geometry')
    end = 2 if name == 'compact' else 6
    check_geometry(model, end, bank)
    ((span, layer),) = strips
    halves = span[1], end * P - (R + probe) - controls.EPS
    if span[0] != -halves[0] or not 0 < halves[0] < halves[1] or layer != 1:
        raise ValueError('Expected a symmetric strip on the first floor layer')
    cores = []
    observations = []
    for a in halves:
        evidence = controls.certify_strip(model, (-a, a), layer, bank)
        evidence.pop('vertices')
        width = F(evidence['width_nm'][0]) / 2
        floor = 5 * P - F(evidence['depth_nm'][0])
        box = Box(point((-a, -width, floor)), point((a, width, 5 * P)))
        if _box_margin(model, box) <= 0:
            raise ArithmeticError('A proposed core is obstructed')
        cores.append(box)
        observations.append(evidence)
    if source['strips'] != [observations[0]]:
        raise ValueError('Changed strip evidence')
    witnesses = []
    for sign in (-1, 1):
        x = sign * (end - 1) * P
        bottom = point((x, P / 2, 4 * P))
        top = point((x, P / 2, 5 * P))
        center = point((0, P / 2, 5 * P))
        if (
            abs(x) <= halves[1]
            or not segment_is_free(model, bottom, top)
            or not segment_is_free(model, top, center)
        ):
            raise ArithmeticError(
                'Expected an uncovered interior and opening at each end'
            )
        witnesses.append([list(map(str, p)) for p in (bottom, top)])
    return dict(
        model_sha256=model.digest,
        probe_nm=str(probe),
        atoms=len(model.atoms),
        half_lengths_nm=_pair(halves),
        end_witnesses_nm=witnesses,
        shape=[e['trial_shape'] for e in observations],
        extended_strip=observations[1],
        opening_nm2=_budget(end, bank, probe, halves, cores, 2),
        volume_nm3=_budget(end, bank, probe, halves, cores, 3),
    )


def study() -> dict:
    """Evaluate the three fixed models with identical precision requirements."""
    reference = {}
    for name, saved in inputs().items():
        reference[name] = [
            reference_cut(name, r, c)
            for r, c in zip(controls.PROBES, saved, strict=True)
        ]
    return dict(
        schema='topomt.benchlab.strip-coverage/1',
        protocol_sha256=PROTOCOL,
        source_sha256=SOURCE,
        cases=reference,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
