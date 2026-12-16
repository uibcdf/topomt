"""Bind the prism profiles to independent references and two transfer controls."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab import square_window_reference as square
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free

PROTOCOL = (
    Path(__file__).resolve().parents[2] / 'devguide/DFND/route_enclosure_protocol.md'
)
DIGEST = '39ba267082d46d80d6cb6051a873583fd8864e24ff14606bb62250919ef3c9b9'
CONTROLS = ('two_gaps', 'obstructed_rays')


def control(name: str) -> Model:
    """Build a held-out variant from the frozen site list and protocol."""
    if name not in CONTROLS or sha256(PROTOCOL.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Unknown control or changed protocol')
    full = square.model('extension_7')
    layers = (0, 3, 4, 8) if name == 'two_gaps' else (0, 8)
    atoms = tuple(a for a in full.atoms if a.source_id // 4 in layers)
    box = Box(atoms[0].center, atoms[-1].center)
    if name == 'obstructed_rays':
        offsets = ((-0.0875, 0), (0.0875, 0), (0, -0.0875), (0, 0.0875))
        atoms += tuple(
            Atom(i, point([x, y, 0.75]), F(0.01))
            for i, (x, y) in enumerate(offsets, 36)
        )
    digest = sha256(f'{square.INPUT}/{DIGEST}/{name}'.encode()).hexdigest()
    return Model(
        atoms, full.probe, box, digest, interpretation='received_binary64_nm'
    ).with_center_hull()


def control_reference(name: str) -> dict:
    """Certify the hull and independently check the additional escape routes."""
    source = control(name)
    a = F(0.175)
    ends = {'entry': point([0, 0, 0]), 'exit': point([0, 0, 1.5])}
    if name == 'two_gaps':
        ends['first'] = point([a, 0, F(9, 32)])
        ends['second'] = point([a, 0, F(9, 8)])
        return _measure(source, ends)
    z = F(3, 4)
    normals = [point([x, y, z]) for x, y in ((a, 0), (-a, 0), (0, a), (0, -a))]
    corners = [point([x, y, z]) for x, y in product((-a, a), repeat=2)]
    target = point([0, 0, z])
    ends.update({f'corner{i}': p for i, p in enumerate(corners)})
    result = _measure(source, ends)
    result['normal_clear'] = [segment_is_free(source, target, p) for p in normals]
    result['diagonal_clear'] = [segment_is_free(source, target, p) for p in corners]
    return result
