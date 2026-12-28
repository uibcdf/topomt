"""Check a five-ring channel independently of its DFND partition."""

import argparse
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.rectangular_throats import (
    CASE,
    UNIT,
    _measure_tube,
    _position,
    _tube,
)
from devtools.reference_validator.model import Model

PROTOCOL = '44e9c1843566f66df298938b6a2d48a1431066b3abde6060d0a5f818affc0298'
REFERENCE = '5f4ab6ff9216016552040f191ed1f3cc4bc5814f9a95f459f355dcb107cf071a'
RINGS = ((-112, 38), (-64, 39), (-16, 40), (48, 40), (112, 38))


def model() -> Model:
    """Build the immutable held-out control in source order."""
    if sha256((CASE / 'axial_chain_protocol.md').read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed axial chain protocol')
    return _tube(RINGS, PROTOCOL)


def anchors() -> dict:
    """Identify the four interval midpoints and the two exterior openings."""
    return {
        name: _position(x)
        for name, x in zip(
            ('a', 'b', 'c', 'd', 'west', 'east'),
            (-88, -40, 16, 80, -112, 112),
            strict=True,
        )
    }


def reference() -> dict:
    """Measure every slab, portal and change at the two closure radii."""
    return _measure_tube(model(), RINGS, anchors(), [r * UNIT for r in (39, 40, 41)])


def frozen() -> dict:
    """Read the sealed all-atom intervals and component incidences."""
    record = _read(CASE / 'axial_chain_reference_v1.json.gz', REFERENCE)
    if record['model_sha256'] != model().digest:
        raise ValueError('Unexpected axial chain model')
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, reference())
