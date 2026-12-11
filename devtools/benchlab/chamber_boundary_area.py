"""Bound accessible cross-sectional areas in the chamber study sleeves."""

import argparse
import gzip
import json
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path

from devtools.benchlab.chamber_boundary_sections import (
    CASE as SERIAL_CASE,
)
from devtools.benchlab.chamber_boundary_sections import (
    DIRECTIONS,
    _nearby,
    _rectangle,
    serial_model,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.neck_control_predictions import model as neck_model
from devtools.benchlab.tetrahedron_connectivity import Point, _boundary_count
from devtools.benchlab.two_offset_windows import model as offset_model
from devtools.reference_validator.model import Model
from devtools.reference_validator.verify.geometry import contains

SECTIONS_SHA256 = '485d8169c70641b5e86ce74b7fe9a45c488347f5f0a8bff96a78e5bbace3cfa6'
DEPTH = 9
Disk = tuple[Fraction, Fraction, Fraction]


def area_bounds(
    source: Model, section: tuple[Point, ...], *, depth: int = DEPTH
) -> tuple[Fraction, Fraction]:
    """Enclose free area in an axis-aligned rectangle in square nanometers."""
    coordinates = [sorted(set(v)) for v in zip(*section)]
    fixed = [i for i, v in enumerate(coordinates) if len(v) == 1]
    if len(section) != 4 or len(set(section)) != 4 or len(fixed) != 1 or depth < 0:
        raise ValueError('Expected a rectangle and a nonnegative subdivision depth')
    (axis,) = fixed
    u, v = [i for i in range(3) if i != axis]
    if (
        len(coordinates[u]) != 2
        or len(coordinates[v]) != 2
        or not all(contains(source.domain, corner) for corner in section)
    ):
        raise ValueError('Expected a rectangle contained in the model domain')
    disks = []
    for atom in _nearby(source, section, source.probe):
        radius_squared = (atom.radius + source.probe) ** 2 - (
            atom.center[axis] - coordinates[axis][0]
        ) ** 2
        if radius_squared > 0:
            disks.append((atom.center[u], atom.center[v], radius_squared))
    return _free_area((*coordinates[u], *coordinates[v]), disks, depth)


def area_bounds_over_slab(
    source: Model,
    axis: int,
    slab: tuple[Fraction, Fraction],
    half: Fraction,
    *,
    depth: int = DEPTH,
) -> tuple[Fraction, Fraction]:
    """Enclose the free area of every square section in one axial interval."""
    a, b = slab
    if axis not in (0, 1, 2) or a > b or half <= 0 or depth < 0:
        raise ValueError('Expected a valid axial slab and a positive square half-width')
    if not all(
        contains(source.domain, corner)
        for x in slab
        for corner in _rectangle(axis, x, half, half)
    ):
        raise ValueError('The slab must lie inside the model domain')
    u, v = [i for i in range(3) if i != axis]
    largest: list[Disk] = []
    smallest: list[Disk] = []
    zero = Fraction()
    for atom in source.atoms:
        xyz = atom.center
        radius = atom.radius + source.probe
        near = max(a - xyz[axis], xyz[axis] - b, zero)
        far = max(abs(a - xyz[axis]), abs(b - xyz[axis]))
        upper_squared = radius**2 - near**2
        lower_squared = radius**2 - far**2
        lateral = (
            max(abs(xyz[u]) - half, zero) ** 2 + max(abs(xyz[v]) - half, zero) ** 2
        )
        if upper_squared > lateral:
            largest.append((xyz[u], xyz[v], upper_squared))
        if lower_squared > lateral:
            smallest.append((xyz[u], xyz[v], lower_squared))
    limits = (-half, half, -half, half)
    return _free_area(limits, largest, depth)[0], _free_area(limits, smallest, depth)[1]


def _free_area(
    limits: tuple[Fraction, ...], disks: list[Disk], depth: int
) -> tuple[Fraction, Fraction]:
    # Scale once so all subdivisions and disk predicates use exact integers.
    scale = (2**depth) * lcm(
        *(x.denominator for x in limits), *(x.denominator for d in disks for x in d)
    )
    circles = [(int(x * scale), int(y * scale), int(r * scale**2)) for x, y, r in disks]
    left, right, bottom, top = (int(x * scale) for x in limits)
    lower, upper = _tiles(left, right, bottom, top, circles, depth)
    return Fraction(lower, scale**2), Fraction(upper, scale**2)


def _tiles(
    x0: int,
    x1: int,
    y0: int,
    y1: int,
    disks: list[tuple[int, int, int]],
    depth: int,
) -> tuple[int, int]:
    area = (x1 - x0) * (y1 - y0)
    crossing = []
    for x, y, radius_squared in disks:
        if max(x0 - x, x - x1, 0) ** 2 + max(y0 - y, y - y1, 0) ** 2 >= radius_squared:
            # Any tangency occupies zero area.
            continue
        if (
            max(abs(x - x0), abs(x - x1)) ** 2 + max(abs(y - y0), abs(y - y1)) ** 2
            <= radius_squared
        ):
            return 0, 0
        crossing.append((x, y, radius_squared))
    if not crossing:
        return area, area
    if depth == 0:
        return 0, area
    xmid, ymid = (x0 + x1) // 2, (y0 + y1) // 2
    lower, upper = 0, 0
    for a, b in ((x0, xmid), (xmid, x1)):
        for c, d in ((y0, ymid), (ymid, y1)):
            lo, hi = _tiles(a, b, c, d, crossing, depth - 1)
            lower += lo
            upper += hi
    return lower, upper


def measure_arm(
    source: Model, name: str, stations: list[Fraction], h: Fraction
) -> dict:
    """Measure the same square sleeves used by the radius control scan."""
    axis, sign = DIRECTIONS[name]
    rows = []
    for station in stations:
        section = _rectangle(axis, sign * station, h / 2, h / 2)
        bounds = area_bounds(source, section)
        atoms = _nearby(source, section, source.probe)
        rows.append(
            dict(
                distance_nm=str(station),
                area_nm2=list(map(str, bounds)),
                free_sections=_boundary_count([section], atoms, source.probe),
            )
        )
    return dict(samples=rows)


def measure_controls() -> dict:
    """Measure the four known controls on the frozen radius scan stations."""
    raw = (SERIAL_CASE / 'sections_v1.json.gz').read_bytes()
    if sha256(raw).hexdigest() != SECTIONS_SHA256:
        raise ValueError('The radius scan differs from the registered archive')
    reference = json.loads(gzip.decompress(raw))
    r = float(Fraction(reference['probe_nm']))
    models = dict(
        long_arm=neck_model('long_arm', r),
        moved_neck=neck_model('moved_neck', r),
        two_offset_windows=offset_model(r),
        serial_necks=serial_model(),
    )
    cases = {}
    for name, model in models.items():
        row = reference['cases'][name]
        if model.digest != row['model_sha256']:
            raise ValueError('The area and radius scans require the same model')
        cases[name] = dict(
            model_sha256=model.digest,
            arms={
                k: measure_arm(
                    model,
                    k,
                    [Fraction(s['distance_nm']) for s in row['arms'][k]['samples']],
                    Fraction(1, 4),
                )
                for k in DIRECTIONS
            },
        )
    return dict(
        schema='topomt.benchlab.chamber-boundary.area-controls/1',
        depth=DEPTH,
        probe_nm=reference['probe_nm'],
        radius_scan_sha256=SECTIONS_SHA256,
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('controls', type=Path)
    args = parser.parse_args()
    _write(args.controls, measure_controls())
