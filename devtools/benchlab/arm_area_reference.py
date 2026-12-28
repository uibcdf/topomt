"""Integrate the central passage between two opposing pairs of disks."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import staggered_window as arms
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import _nearby, _rectangle
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Model
from devtools.reference_validator.verify._interval import (
    _exact,
    _Interval,
    _outward,
    _sqrt,
)
from devtools.reference_validator.verify.corner_volume import _atan

CASE = arms.PROTOCOL_PATH.parent
PROTOCOL = '0c7ca86b79590c04c5f358c190c61f9ee69dc48eb38c12893c0acc302cb60049'
H = F(1, 4)
CUTS = (F(1, 2), F(39, 32), F(5, 4), F(41, 32))
LOCAL = (F(1, 64), F(1, 32))


def comparisons() -> list[tuple[F, F]]:
    """Return the nine predeclared stations and steps in nm."""
    return [(x, h) for x in CUTS for h in LOCAL] + [(arms.CENTER, H)]


def _central_area(ry2: F, rz2: F) -> _Interval:
    # Divide transverse coordinates by H. In the positive quadrant
    # the two exposed arcs meet at (u, v), with u - v = delta.
    if not all(F(34, 64) < r < 1 for r in (ry2, rz2)):
        raise ValueError('The four disks must enclose the central patch')
    delta = (rz2 - ry2) / 2
    one, two = _exact(1), _exact(2)
    s = one - _sqrt(ry2 + rz2 - 1 - delta**2, 96)
    u, v = (s + _exact(delta)) / two, (s - _exact(delta)) / two
    if not all(0 < value.lower <= value.upper < F(3, 8) for value in (u, v)):
        raise ArithmeticError('Unexpected arc intersection')
    alpha = _atan(v / (one - u), 96)
    beta = _atan(u / (one - v), 96)
    area = _exact(2 * H * H) * (s - _exact(ry2) * alpha - _exact(rz2) * beta)
    return _outward(area, 80)


def section(source: Model, x: F) -> dict:
    """Bound the patch in nm² after checking the four-disk geometry."""
    # Every point with 3/8 <= max(|y|, |z|)/H <= 1/2 is excluded by
    # a cardinal disk when both squared radii exceed (5/8)^2 + (3/8)^2.
    inner = 3 * H / 8
    nearby = _nearby(source, _rectangle(0, x, inner, inner), source.probe)
    disks = {
        a.center[1:]: ((a.radius + source.probe) ** 2 - (x - a.center[0]) ** 2) / H**2
        for a in nearby
    }
    y, opposite_y = (H, F(0)), (-H, F(0))
    z, opposite_z = (F(0), H), (F(0), -H)
    if (
        len(nearby) != 4
        or set(disks) != {y, opposite_y, z, opposite_z}
        or disks[y] != disks[opposite_y]
        or disks[z] != disks[opposite_z]
    ):
        raise ValueError('Expected two opposing pairs of equal disks and no intruders')
    area = _central_area(disks[y], disks[z])
    # A separate square subdivision includes every intersecting sphere.
    lo, hi = area_bounds(source, _rectangle(0, x, H / 2, H / 2))
    if not lo <= area.lower <= area.upper <= hi or area.lower <= 0:
        raise ArithmeticError('Arc and square bounds disagree')
    return dict(
        wall_indices=sorted(a.source_id for a in nearby),
        area_nm2=[str(area.lower), str(area.upper)],
        grid_nm2=[str(lo), str(hi)],
    )


def reference() -> dict:
    """Rebuild the two area profiles without reading any DFND output."""
    if sha256((CASE / 'arm_area_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed arm area protocol')
    models, paths = arms.arms()
    stations = sorted({z for x, h in comparisons() for z in (x - h, x, x + h)})
    return dict(
        schema='topomt.benchlab.arm-area-reference/1',
        protocol_sha256=PROTOCOL,
        direction_nm=[list(map(str, p)) for p in paths['turned'][:2]],
        cases={
            name: dict(
                source_sha256=source.digest,
                probe_nm=str(source.probe),
                stations={str(x): section(source, x) for x in stations},
            )
            for name, source in models.items()
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, reference())
