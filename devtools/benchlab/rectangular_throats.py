"""Test axial chamber ownership in rectangular tubes at exact closure radii."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import inf, nextafter
from pathlib import Path

from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.two_chamber_tube import CASE
from devtools.reference_validator.model import Atom, Box, Model, point, record_digest
from devtools.reference_validator.verify._interval import _exact, _outward, _sqrt
from devtools.reference_validator.verify.corner_volume import _atan
from devtools.reference_validator.volume_request import VolumeRequest

PROTOCOL = 'be36b5493ed7b8fe82dc82cae676e0a71c63b76560806a262d6cdc1241ce2ed8'
UNIT = F(1, 256)
RINGS = {
    'single': ((-64, 38), (16, 40), (80, 39)),
    'tied': ((-64, 38), (-16, 40), (16, 40), (80, 39)),
    'unequal': ((-64, 38), (-16, 39), (16, 40), (80, 39)),
}


def _position(x, y=0, z=0):
    return point((x * UNIT, y * UNIT, z * UNIT))


def model(case: str) -> Model:
    """Construct the full center hull and all corner sites in source order."""
    if (
        sha256((CASE / 'rectangular_throats_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed rectangular tube protocol')
    return _tube(RINGS[case], record_digest([PROTOCOL, case]))


def _tube(rings, identity):
    rows = product(rings, (-48, 48), (-64, 64))
    return Model(
        tuple(
            Atom(i, _position(x, y, z), r * UNIT)
            for i, ((x, r), y, z) in enumerate(rows)
        ),
        39 * UNIT,
        Box(_position(rings[0][0], -48, -64), _position(rings[-1][0], 48, 64)),
        identity,
        interpretation='received_binary64_nm',
    )


def _anchors(case):
    positions = {'left': -40}
    if case != 'single':
        positions['middle'] = -3
    positions.update(right=48, west=-64, east=80)
    return {name: _position(x) for name, x in positions.items()}


def _radii(case):
    probes = {i * UNIT for i in range(39, 44)}
    for _, r in RINGS[case][1:-1]:
        probes.add(F(nextafter(float((80 - r) * UNIT), -inf)))
    return sorted(probes)


def _portal_area(source, x):
    # All disks at a given corner are concentric. Integrate the free
    # rectangle beyond the largest disk in one quadrant and use symmetry.
    a, b = 48 * UNIT, 64 * UNIT
    radius2 = max(
        (atom.radius + source.probe) ** 2 - (atom.center[0] - x * UNIT) ** 2
        for atom in source.atoms
    )
    if not b * b < radius2 < a * a + b * b:
        raise ValueError('Expected a free central patch between the four disks')
    u, v = _sqrt(radius2 - b * b, 128), _sqrt(radius2 - a * a, 128)
    # Angle from (a,v) to (u,b). The cross product and dot product are positive.
    edges = _exact(b) * u + _exact(a) * v
    angle = _atan((_exact(a * b) - u * v) / (_exact(a) * u + _exact(b) * v), 128)
    area = _outward(
        _exact(4 * a * b) - _exact(2) * (edges + _exact(radius2) * angle), 96
    )
    return [str(area.lower), str(area.upper)]


def _profile(source, anchors):
    row = _measure(source, anchors)
    hits = row['locations']
    owners = list(dict.fromkeys(h['region'] for h in hits.values() if h['free']))
    rooms = []
    for owner in owners:
        names = [k for k, h in hits.items() if h['region'] == owner and h['free']]
        patches = [hits[n]['opening'] for n in names if n in ('west', 'east')]
        cores = [n for n in names if n not in ('west', 'east')]
        if not cores or sorted(patches) != sorted(row['incidence'][str(owner)]):
            raise ArithmeticError('Unassigned room or outlet in the independent sweep')
        rooms.append(dict(cores=cores, outlets=[n for n in names if n not in cores]))
    if len(owners) != row['regions']:
        raise ArithmeticError('An additional region needs a witness')
    return dict(
        probe_nm=str(source.probe), rooms=rooms, topology_sha256=row['topology_sha256']
    )


def reference(case: str) -> dict:
    """Measure all components and each clipped room independently of DFND."""
    return _measure_tube(model(case), RINGS[case], _anchors(case), _radii(case))


def _measure_tube(source, rings, anchors, radii):
    parts = []
    for (x, _), (y, _) in pairwise(rings):
        box = Box(_position(x, -48, -64), _position(y, 48, 64))
        parts.append(
            _measure(
                replace(source, domain=box),
                {'start': _position(x), 'end': _position(y)},
                VolumeRequest(absolute_nm3=F(1, 10**9)),
            )
        )
    return dict(
        model_sha256=source.digest,
        sweep=[_profile(replace(source, probe=r), anchors) for r in radii],
        parts=parts,
        portals=[
            dict(
                x_nm=str(x * UNIT),
                closure_nm=str((80 - r) * UNIT),
                area_nm2=_portal_area(source, x),
            )
            for x, r in rings[1:-1]
        ],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(
        args.output,
        dict(protocol_sha256=PROTOCOL, cases={k: reference(k) for k in RINGS}),
    )
