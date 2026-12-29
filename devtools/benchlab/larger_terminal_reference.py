"""Check the larger terminal interior and both centers before running DFND."""

import argparse
import gzip
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from devtools.benchlab import terminal_reference as end
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, PROTOCOL, approaches, fixture
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import reprobe_certificate
from devtools.reference_validator.verify._interval import _Interval
from devtools.reference_validator.verify.geometry import _squared

CASE = end.CASE
NAME = 'larger_terminal'
DIGESTS = {
    F(12, 128): 'd5592c6350580225fed3e047fe7babdecba1d60ea3764c7d96a0ac4ab71d1b52',
    F(14, 128): 'e094280498ed852b9a72e3981395630bf0a17bfcd0c12b6b8471675a7b953f91',
    F(16, 128): 'a6c9aeb8d8ca79f33b430093f3875e47bf25cea89c18608e901e44757630b8d3',
    F(17, 128): '8e6ded1227fda1fa0d34800b1f648c82f499826a5be5af55412b6260a5480aa3',
}


def read(probe: F) -> dict:
    """Bind the two center checks to the original and enlarged models."""
    data = _read(CASE / f'{NAME}_{128 * probe}_reference_v1.json.gz', DIGESTS[probe])
    if (
        data['protocol_sha256'] != PROTOCOL
        or F(data['probe_nm']) != probe
        or data['full']['model_sha256'] != fixture(NAME, probe).digest
        or data['original']['topology_sha256']
        != end.read(probe)['full']['topology_sha256']
    ):
        raise ValueError('Unexpected size comparison')
    return data


def positions() -> dict:
    """Keep the original center as an extra station in the larger interior."""
    (path,) = approaches(NAME)
    anchors = end.positions()
    anchors['old_center'] = anchors['recess']
    anchors['recess'] = path[-1]
    return anchors


def distance2(model: Model, position: tuple) -> F:
    """Return the exact nearest site distance squared at a supplied position."""
    return min(_squared(a.center, position) for a in model.atoms)


def check_geometry(model: Model) -> None:
    """Check every exterior face, the two entrance layers and the enlarged block."""
    if (
        model.domain != Box(point((-4 * H, -2 * H, -4 * H)), point((8 * H, 2 * H, 0)))
        or model.probe not in PROBES
        or any(a.radius != H / 2 for a in model.atoms)
    ):
        raise ValueError('Expected the enlarged terminal box')
    # In particular the layer at x=4 has exactly one vacancy. The vacant
    # axis continues through x=3 and x=5. All non-top hull faces are full.
    sites = {a.center for a in model.atoms}
    for x, y, z in product(range(-4, 9), range(-2, 3), range(-4, 1)):
        trench = abs(x) <= 3 and abs(y) <= 1 and z >= -1
        neck = (x, y, z) == (4, 0, -1)
        interior = 5 <= x <= 7 and abs(y) <= 1 and -3 <= z <= -1
        if ((x * H, y * H, z * H) in sites) == (trench or neck or interior):
            raise ValueError('The exposed face, neck or block changed')
    if len(sites) != 255 or len(model.atoms) != 255:
        raise ValueError('The lattice contains extra sites')


def distal_box(model: Model, cut: F) -> Model:
    """Retain the full transverse extent and verify dominance on the cut side."""
    check_geometry(model)
    return end.distal_box(model, cut)


def area(probe: F, name: str) -> _Interval:
    """Use the four arcs at the same abscissas after checking the larger box."""
    check_geometry(fixture(NAME, probe))
    return end.area(probe, name)


def reference(probe: F, *, previous: dict | None = None) -> dict:
    """Certify all enlarged volumes and recheck the new station on the old model."""
    model = fixture(NAME, probe)
    check_geometry(model)
    anchors = positions()
    proof = None
    if previous is not None:
        source = fixture(NAME, F(previous['probe_nm']))
        proof = reprobe_certificate(source, previous['proof'], model)
    data = end._reference(model, anchors, distal_box, axis=0, case=NAME, proof=proof)
    original = fixture('terminal', probe)
    old, _ = _measure_with_context(original, anchors, proof=end.read(probe)['proof'])
    data['original'] = old
    # A moving center would mix a geometry change with a change of station.
    for case, row in [(model, data['full']), (original, old)]:
        loc = row['locations']
        room = loc['old_center']['region']
        if room is None or (room == loc['middle']['region']) != (probe < H / 2):
            raise ArithmeticError('The old station changed access unexpectedly')
        for key in ('old_center', 'recess'):
            free = distance2(case, anchors[key]) > (H / 2 + probe) ** 2
            if loc[key]['free'] != free or loc[key]['region'] != (
                room if free else None
            ):
                raise ArithmeticError('Unexpected ownership at a fixed station')
    return data


if __name__ == '__main__':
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
