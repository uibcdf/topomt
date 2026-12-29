"""Freeze independent wall and contact areas for the registered chain study."""

import argparse
from dataclasses import replace
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import axial_chain_reference as chain
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_atom_roles import _reference
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.rectangular_throats import _position
from devtools.reference_validator.model import Atom, Box, Model, record_digest
from devtools.reference_validator.verify._interval import _exact

PROTOCOL = '28d75a13bc8838b941b62a8ac94273eb5d96ed7662e02e4c80edf310a0d838b4'
REFERENCE = '2c65b75bae7115f22cbae771a88c88d2b7cd7cac0bab8eb650287c32f8a7cf65'


def model(name: str) -> Model:
    """Keep the original balls or add one buried ball at each inner corner."""
    if (
        sha256(
            (chain.CASE / 'serial_registration_protocol.md').read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed serial chamber protocol')
    source = chain.model()
    if name == 'original':
        return source
    if name != 'buried':
        raise ValueError('Unknown chain variant')
    extra = []
    for i, ((x, _), y, z) in enumerate(
        product(chain.RINGS[1:-1], (-42, 42), (-54, 54))
    ):
        a = Atom(20 + i, _position(x + 5, y, z), 8 * chain.UNIT)
        b = source.atoms[4 + i]
        distance2 = sum((u - v) ** 2 for u, v in zip(a.center, b.center, strict=True))
        if a.radius >= b.radius or distance2 >= (b.radius - a.radius) ** 2:
            raise ValueError('An extra site could change the boundary')
        extra.append(a)
    return replace(
        source,
        atoms=source.atoms + tuple(extra),
        source_sha256=record_digest([PROTOCOL, source.digest]),
    )


def _room(source, lo, hi):
    box = Box(_position(lo, -48, -64), _position(hi, 48, 64))
    digest, contacts, walls = _reference(source, box)
    rows = []
    for a in source.atoms:
        kind = contacts.get(a.source_id, {}).get('kind', 'excluded')
        area = walls.get(a.source_id, _exact(0))
        scale = (a.radius / (a.radius + source.probe)) ** 2
        bounds = (area.lower, area.upper)
        rows.append(
            dict(
                kind=kind,
                wall_nm2=list(map(str, bounds)),
                contact_nm2=[str(v * scale) for v in bounds],
            )
        )
    return dict(topology_sha256=digest, atoms=rows)


def reference() -> dict:
    """Use the checker on the fixed slabs before consulting a DFN."""
    result: dict = dict(protocol_sha256=PROTOCOL)
    for name in ('original', 'buried'):
        source = model(name)
        result[name] = [_room(source, x, y) for (x, _), (y, _) in pairwise(chain.RINGS)]
    return result


def frozen() -> dict:
    """Check the protocol and digest of the archived wall intervals."""
    saved = _read(chain.CASE / 'serial_chamber_reference_v1.json.gz', REFERENCE)
    if saved['protocol_sha256'] != PROTOCOL:
        raise ValueError('Unexpected serial chamber protocol')
    return saved


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, reference())
