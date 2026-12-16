"""Independent barriers and escape witnesses on the open U and its side window."""

import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.catalog_reference import catalog_hull_model, uniform_pdb_model
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free

ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / 'docs/content/benchlab/synthetic/open_u_channel'
PLAN = ROOT / 'devguide/DFND/u_section_protocol.md'
PROTOCOL = 'b8ab5374ccef1abf14664ee3d53cfd97a3ec10d8960b85f244bbb5ed23089872'
RECEIPT = '05fa6c99082f02b9f539a33130d9712ea25cfdba2e98d4f77888adf16b22a5db'
CASES = ('original', 'window')
X = F('0.45')
SIDE = F(0.9)
TOP = F(1.2)


def model(name: str) -> Model:
    """Authenticate the parent and keep the source IDs of all surviving atoms."""
    raw = (CASE / 'reference_v1.json').read_bytes()
    if name not in CASES or sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Unknown control or changed protocol')
    if sha256(raw).hexdigest() != RECEIPT:
        raise ValueError('Parent receipt changed')
    receipt = json.loads(raw)
    pdb = CASE / 'input.pdb'
    original = catalog_hull_model(pdb, receipt, receipt['profiles'][0])
    if name == 'original':
        return original
    base = uniform_pdb_model(
        pdb, receipt['pdb_sha256'], original.atoms[0].radius, original.probe
    )
    atoms = tuple(a for a in base.atoms if a.source_id + 1 not in (92, 93, 97, 98))
    variant = replace(base, atoms=atoms, source_sha256=PROTOCOL).with_center_hull()
    if set(variant.domain.vertices) != set(original.domain.vertices):
        raise ValueError('The hull changed')
    return variant


def _p(x, z):
    return point([x, 0, z])


def path(source: Model) -> list[tuple]:
    """Certify the five prescribed segments including the two bevels."""
    q = F('0.06')
    route = [
        _p(-X, TOP),
        _p(-X, X + q),
        _p(-X + q, X),
        _p(X - q, X),
        _p(X, X + q),
        _p(X, TOP),
    ]
    if not all(
        segment_is_free(source, a, b)
        for a, b in zip(route[:-1], route[1:], strict=True)
    ):
        raise ValueError('The prescribed U is obstructed')
    return route


def thresholds(source: Model) -> dict[str, list[str]]:
    """Bound the three changes and the common escape width with dyadic roots."""
    radius = source.atoms[0].radius + source.probe
    h = _sqrt(radius**2 - F(0.15) ** 2, 96)
    onset = _exact(F(0.3)) + h
    split = _exact(F(0.9)) - h
    end = _exact(TOP) - h
    limits = dict(onset=onset, split=split, end=end, shared_nm=split - onset)
    return {name: [str(z.lower), str(z.upper)] for name, z in limits.items()}


def _covered(source, x, z):
    # Closed subintervals inside each obstacle suffice to prove a barrier.
    spans = []
    for a in source.atoms:
        u, y, v = a.center
        cut = (a.radius + source.probe) ** 2 - (x - u) ** 2 - (z - v) ** 2
        if cut >= 0:
            dy = _sqrt(cut, 128).lower
            spans.append((y - dy, y + dy))
    edge = -F(0.45)
    for left, right in sorted(spans):
        if left > edge:
            break
        edge = max(edge, right)
    return edge >= F(0.45)


def _horizontal(source, z, window):
    left, right, side = _p(-X, z), _p(X, z), _p(SIDE, z)
    radius2 = (source.atoms[0].radius + source.probe) ** 2
    together = z < SIDE and (z - SIDE) ** 2 + F(0.15) ** 2 > radius2
    present = window and min((z - F(0.3)) ** 2, (TOP - z) ** 2) + F(0.15) ** 2 > radius2
    for x, a, b, allowed in (
        (F(0), left, right, together),
        (SIDE, right, side, present),
    ):
        if segment_is_free(source, a, b) != allowed or (
            not allowed and not _covered(source, x, z)
        ):
            raise ValueError('Inconclusive segment or barrier')
    outlet = ['side'] if present else []
    return dict(
        stations=dict(left=left, right=right),
        normal=(0, 0, 1),
        together=together,
        present=outlet,
        reachable=dict(left=outlet if together else [], right=outlet),
    )


def targets(name: str, source: Model) -> dict:
    """Assign expected in-plane access from independently checked cuts."""
    heights = {f'z{z}': F(z) / 10 for z in ('5.5', '6', '7.5', '9.5')}
    if name == 'window':
        for key, pair in thresholds(source).items():
            if key != 'shared_nm':
                heights[key + '_below'] = F(pair[0]) - F(1, 2**44)
                heights[key + '_above'] = F(pair[1]) + F(1, 2**44)
    rows = {k: _horizontal(source, z, name == 'window') for k, z in heights.items()}
    rows['bridge'] = dict(
        stations=dict(middle=_p(0, X)),
        normal=(1, 0, 0),
        present=[],
        reachable=dict(middle=[]),
    )
    for sign, side, other in ((-1, 'left', 'right'), (1, 'right', 'left')):
        # At z=0 and z=TOP these planes hit opposite ends of the box.
        end = _p(-sign * (TOP - 2 * X), TOP)
        if not point_is_free(source, end) or not _covered(source, 0, 2 * X):
            raise ValueError('Unproved bevel exit or barrier')
        rows[side + '_bevel'] = dict(
            stations={side: _p(sign * F('0.42'), F('0.48'))},
            normal=(sign, 0, 1),
            present=[other],
            reachable={side: []},
        )
    return rows
