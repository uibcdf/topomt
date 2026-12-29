"""Check the lateral recess in its own 233-atom box before comparing it to the end."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from devtools.benchlab import terminal_reference as end
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, PROTOCOL, approaches, fixture
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import reprobe_certificate
from devtools.reference_validator.verify._interval import _Interval

CASE = end.CASE
AXIS = 1
DIGESTS = {
    F(12, 128): 'f91659e47f2d436b3df7d8b28291ec7eb0b2cb4a6c0cfb5b1022cd68643d3dc4',
    F(14, 128): 'de81cf92e6c6a464377f5f397b6dafaaef99a8576013b4888d137e2542439b07',
    F(16, 128): '1a886a2d3e427080ea6987ae42bb468454a1fe47c54a6eb5e042699f6655fb1e',
    F(17, 128): 'ebc8cc84114396a1ff44b2a2df01d5cdb3b241b6661ac2c4dcf40be7d3912e0e',
}


def read(probe: F) -> dict:
    """Receive the verified box, cropped volumes and original atom IDs."""
    model = fixture('lateral', probe)
    record = _read(CASE / f'lateral_{128 * probe}_reference_v1.json.gz', DIGESTS[probe])
    if (
        record['protocol_sha256'] != PROTOCOL
        or record['full']['model_sha256'] != model.digest
        or F(record['probe_nm']) != probe
    ):
        raise ValueError('Unexpected lateral reference')
    return record


def move(xyz: tuple[F, F, F]) -> tuple[F, F, F]:
    """Carry a terminal recess position into the side frame in nm."""
    x, y, z = xyz
    return -y, x - 2 * H, z


def positions() -> dict:
    """Keep the exposed course fixed while carrying the neck and interior."""
    pts = end.positions()
    for k in (*end.PLANES, 'recess'):
        pts[k] = move(pts[k])
    (path,) = approaches('lateral')
    if pts['neck'] != path[2] or pts['recess'] != path[-1]:
        raise ArithmeticError('The transferred endpoints moved off the specified route')
    return pts


def check_neck(model: Model) -> None:
    """Require the full neck plane except one vacancy and an empty axis nearby."""
    centers = {a.center for a in model.atoms}
    expected = {(x * H, 2 * H, z * H) for x, z in product(range(-4, 5), range(-3, 1))}
    expected.remove((F(0), 2 * H, -H))
    if (
        not isinstance(model.domain, Box)
        or model.domain
        != Box(point((-4 * H, -2 * H, -3 * H)), point((4 * H, 5 * H, 0)))
        or any(a.radius != H / 2 or any(v % H for v in a.center) for a in model.atoms)
        or {p for p in centers if p[1] == 2 * H} != expected
        or any((0, y * H, -H) in centers for y in (1, 3))
    ):
        raise ValueError('A change to the neck invalidates the four-disk reference')


def area(probe: F, name: str) -> _Interval:
    """Use the same four arcs after checking all sites in the lateral frame."""
    check_neck(fixture('lateral', probe))
    return end.area(probe, name)


def distal_box(model: Model, cut: F) -> Model:
    """Crop only after proving that the outer strips are covered and dominated."""
    check_neck(model)
    if cut not in {positions()[k][1] for k in end.PLANES} or model.probe not in PROBES:
        raise ValueError('Unregistered lateral section')
    centers = {a.center for a in model.atoms}
    # On either outer strip every coordinate is within h/2 of a retained
    # lattice point. For y < 2h the first retained layer is at most h/4 away.
    outside = {
        (x * H, y * H, z * H)
        for x, y, z in product((-4, -3, -2, 2, 3, 4), range(2, 6), range(-3, 1))
    }
    if not outside <= centers or (H / 2 + model.probe) ** 2 <= 3 * H**2 / 4:
        raise ValueError('The outer strips may contain free centers')
    # For y >= cut, the y=2h layer dominates any closer omitted
    # front site. On |x| <= 2h a site at x=±2h dominates a farther one.
    for atom in model.atoms:
        x, y, z = atom.center
        if y < 2 * H and cut - y <= atom.radius + model.probe:
            if cut <= (y + 2 * H) / 2 or (x, 2 * H, z) not in centers:
                raise ValueError('An omitted front site could affect the recess')
    atoms = tuple(
        a for a in model.atoms if abs(a.center[0]) <= 2 * H and a.center[1] >= 2 * H
    )
    domain = Box(point((-2 * H, cut, -3 * H)), point((2 * H, 5 * H, 0)))
    return replace(model, atoms=atoms, domain=domain)


def reference(probe: F, *, previous: dict | None = None) -> dict:
    """Recheck geometry and integrate all free volumes on the lateral input."""
    model = fixture('lateral', probe)
    check_neck(model)
    proof = None
    if previous is not None:
        source = fixture('lateral', F(previous['probe_nm']))
        proof = reprobe_certificate(source, previous['proof'], model)
    return end._reference(
        model, positions(), distal_box, axis=AXIS, case='lateral', proof=proof
    )


if __name__ == '__main__':
    import gzip
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe_nm', type=F, choices=PROBES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--previous', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    previous = (
        json.loads(gzip.decompress(args.previous.read_bytes()))
        if args.previous
        else None
    )
    _write(args.output, reference(args.probe_nm, previous=previous))
