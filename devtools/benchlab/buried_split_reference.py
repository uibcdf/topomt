"""Check an unchanged steric space with a forced tetrahedron across its throat."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from math import sqrt
from pathlib import Path

from devtools.benchlab import moving_throat as tube
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.two_chamber_tube import CASE
from devtools.reference_validator.model import Atom, Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import _squared, contains, volume

PROTOCOL = '57fd8a9435f207eb3c2f2faacb3ac3c4c561f9ef4607f772a6900ba446a98a0c'
INPUT = '1c06a2a5db81f8aacc5183d093b022110779c600497a1d86f74b41ded252f98a'


def spec() -> dict:
    """Bind the inserted atoms to the existing four-ring tube."""
    raw = (CASE / 'buried_split_v1.json').read_bytes()
    cfg = json.loads(raw)
    if (
        sha256(raw).hexdigest() != INPUT
        or sha256((CASE / 'buried_split_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or cfg['parent_input_sha256'] != tube.INPUT
    ):
        raise ValueError('The registered geometry or protocol changed')
    return cfg


def fixture(name: str) -> Model:
    """Use the parent tube and change its left end before adding buried centers."""
    cfg = spec()
    base = tube.model_for(cfg['parent'])
    left = base.atoms[4].radius + Fraction(
        cfg['left_radius_offset_from_throat_nm'][name]
    )
    atoms = tuple(replace(a, radius=left) if a.source_id < 4 else a for a in base.atoms)
    extra = tuple(
        Atom(i, point((x, y, z)), Fraction(r)) for i, _, x, y, z, r in cfg['insertions']
    )
    return replace(base, atoms=atoms + extra, source_sha256=INPUT)


def central_cell(model: Model) -> Tetrahedron:
    """Prove containment and strict unweighted Delaunay membership."""
    atoms = {a.source_id: a for a in model.atoms}
    for i, parent, *_ in spec()['insertions']:
        a, b = atoms[i], atoms[parent]
        if not (
            contains(model.domain, a.center)
            and a.radius < b.radius
            and _squared(a.center, b.center) < (b.radius - a.radius) ** 2
        ):
            raise ValueError('Inserted ball must be strictly contained')
    cell = Tetrahedron(tuple(atoms[i].center for i in range(16, 20)))
    center = point((-0.25, 0, 0))
    (radius2,) = {_squared(p, center) for p in cell.vertices}
    if any(_squared(a.center, center) <= radius2 for a in model.atoms[:16]):
        raise ValueError('The central circumsphere must be strictly empty')
    for p in anchors().values():
        # A strictly interior point subdivides the tetrahedron into four
        # positive volumes summing to the original volume.
        parts = [
            Tetrahedron((*cell.vertices[:i], p, *cell.vertices[i + 1 :]))
            for i in range(4)
        ]
        if sum(map(volume, parts)) != volume(cell):
            raise ValueError('Axial witness outside the central tetrahedron')
    return cell


def anchors() -> dict:
    """Return the two fixed positions bracketing the central plane in nm."""
    cfg = spec()
    return {
        k: point((x, *cfg['axis_yz_nm']))
        for k, x in zip(('west', 'east'), cfg['local_witness_x_nm'], strict=True)
    }


def certify(model: Model) -> dict:
    """Locate the same anchors independently inside the cell and the whole hull."""
    points = anchors()
    ends = {k: point((x, 0, 0)) for k, x in [('left', -0.75), ('right', 0.75)]}
    local, _ = _measure_with_context(replace(model, domain=central_cell(model)), points)
    hull, _ = _measure_with_context(model, {**points, **ends})
    split = (model.atoms[4].radius + model.probe) ** 2 >= Fraction(9, 32)
    closed = (model.atoms[0].radius + model.probe) ** 2 >= Fraction(9, 32)
    for proof in (local, hull):
        a, b = (proof['locations'][k] for k in points)
        if not (
            a['free']
            and b['free']
            and (a['region'] != b['region']) == split
            and proof['regions'] == 1 + split
        ):
            raise ArithmeticError('Reference disagrees with the predicted split')
    loc = hull['locations']
    if hull['openings'] != 2 - closed or loc['left']['free'] == closed:
        raise ArithmeticError('Unexpected number of openings')
    for end, room in [('left', 'west'), ('right', 'east')]:
        if (end == 'right' or not closed) and loc[end]['opening'] not in hull[
            'incidence'
        ][loc[room]['region']]:
            raise ArithmeticError('Terminal identity changed')
    if not closed and loc['left']['opening'] == loc['right']['opening']:
        raise ArithmeticError('The two terminals must be distinct')
    return dict(probe_nm=float(model.probe), hull=hull, local=local)


def measure(name: str) -> dict:
    """Certify the starting probe and both closure orders without a native query."""
    model = fixture(name)
    probes = {'start': model.probe, 'after': Fraction(0.22)}
    a, b = model.atoms[0].radius, model.atoms[4].radius
    if a != b:
        middle = Fraction(sqrt(9 / 32) - float((a + b) / 2))
        if not (middle + min(a, b)) ** 2 < Fraction(9, 32) < (middle + max(a, b)) ** 2:
            raise ArithmeticError('Independent probe outside the gap')
        probes['between'] = middle
    return {key: certify(replace(model, probe=r)) for key, r in probes.items()}


def run() -> dict:
    """Record independently checked all-atom topology on the matched models."""
    return dict(
        schema='topomt.benchlab.buried-split-reference/1',
        protocol_sha256=PROTOCOL,
        input_sha256=INPUT,
        cases={k: measure(k) for k in spec()['left_radius_offset_from_throat_nm']},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
