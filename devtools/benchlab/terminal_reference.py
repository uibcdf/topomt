"""Certify the terminal trench and its three possible entrances before DFND."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.atomic_junction_reference import LAB
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, PROTOCOL, approaches, fixture
from devtools.reference_validator.model import Atom, Box, Model, decode_point, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.corner_volume import _atan
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.volume_request import VolumeRequest

CASE = LAB / 'trench_and_recess'
PLANES = ('before', 'neck', 'after')
REQUEST = VolumeRequest(absolute_nm3=F(1, 10**9))
DIGESTS = {
    F(12, 128): 'c8fbbff5c5f5c898db93671ddb7e81f2fd2b9d4cfcb90299f4ea41341db92e07',
    F(14, 128): '44439057a8ddcdad9a9d3e157c4347a05f6d1fa313fd07df3f2fd76ef2411cc0',
    F(16, 128): '21ccf08ac1186f536d7d8b122b0cab51c5383571ea5aaec7a4fee930d5b2e8fc',
    F(17, 128): 'b5f6ab087fdfad937c6d2a9f93072cc685d38bbecdf60ed48cff2cf7995803da',
}


def read(probe: F) -> dict:
    """Receive the checked reference at one registered radius, including its proof."""
    model = fixture('terminal', probe)
    record = _read(
        CASE / f'terminal_{128 * probe}_reference_v1.json.gz', DIGESTS[probe]
    )
    if (
        record['protocol_sha256'] != PROTOCOL
        or record['full']['model_sha256'] != model.digest
        or F(record['probe_nm']) != probe
    ):
        raise ValueError('Unexpected terminal reference')
    return record


def area(probe: F, name: str) -> _Interval:
    """Enclose the open area in nm² on a registered plane from its four arcs."""
    if probe not in PROBES or name not in PLANES:
        raise ValueError('Unexpected terminal section')
    offset = positions()[name][0] / H - 4
    radius2 = (probe / H + F(1, 2)) ** 2 - offset**2
    if radius2 >= 1:
        return _exact(0)
    # One octant has 0 <= u <= v < 1 - sqrt(radius2 - u²).
    # The bounding arc meets the diagonal at (w,w). Integrate it
    # once and multiply by eight. Coordinates here are in pitches.
    w = (_exact(1) - _sqrt(2 * radius2 - 1, 96)) / _exact(2)
    angle = _atan(w / (_exact(1) - w), 96)
    return _exact(4 * H**2) * (w - _exact(radius2) * angle)


def positions() -> dict:
    """Use one fixed mouth, trench, gate and recess coordinate system in nm."""
    (route,) = approaches('terminal')
    anchors = dict(recess=route[-1])
    for name, x in zip(('west', 'middle', 'east'), (-2, 0, 2), strict=True):
        anchors[name] = point((x * H, 0, -H / 2))
        anchors['exit_' + name] = point((x * H, 0, 0))
    for name, dx in zip(PLANES, (-1, 0, 1), strict=True):
        anchors[name] = point((route[2][0] + dx * H / 4, 0, -H))
    return anchors


def distal_box(model: Model, cut: F) -> Model:
    """Drop sites dominated everywhere in the registered distal box."""
    if not isinstance(model.domain, Box) or cut not in {
        positions()[k][0] for k in PLANES
    }:
        raise ValueError('Unregistered terminal section')
    domain = Box(point((cut, *model.domain.lower[1:])), model.domain.upper)
    # Every omitted site is out of reach or dominated by one in the x=4h layer.
    retained = tuple(a for a in model.atoms if a.center[0] >= 4 * H)
    sites = {(a.center, a.radius) for a in retained}
    for a in model.atoms:
        x, y, z = a.center
        if x < 4 * H and (
            cut <= (x + 4 * H) / 2 or ((4 * H, y, z), a.radius) not in sites
        ):
            if cut - x <= a.radius + model.probe:
                raise ValueError('An omitted site could affect the distal box')
    return replace(model, domain=domain, atoms=retained)


def free_on_side(
    cell: dict, atom: Atom, probe: F, cut: F, direction: int, *, axis: int = 0
) -> bool:
    """Test the maximum squared distance at all vertices of a clipped power cell."""
    vertices = [decode_point(v) for v in cell['vertices']]
    offsets = [direction * (p[axis] - cut) for p in vertices]
    if max(offsets) <= 0:
        return False
    radius2 = (atom.radius + probe) ** 2
    if any(
        t >= 0 and _squared(v, atom.center) > radius2
        for t, v in zip(offsets, vertices, strict=True)
    ):
        return True
    for i, j in cell['edges']:
        if offsets[i] * offsets[j] < 0:
            q = offsets[i] / (offsets[i] - offsets[j])
            p = point(
                [a + q * (b - a) for a, b in zip(vertices[i], vertices[j], strict=True)]
            )
            if _squared(p, atom.center) > radius2:
                return True
    return False


def walls(model: Model, proof: dict, cut: F, *, axis: int = 0) -> dict:
    """Identify positive-area expanded-sphere patches on each side of a gate."""
    indices = {}
    cells = {c['atom_id']: c for c in proof['cells']}
    for side, sign in [('course', -1), ('recess', 1)]:
        ids = []
        for atom in model.atoms:
            distance = sign * (atom.center[axis] - cut)
            if distance <= -(atom.radius + model.probe):
                continue
            cell = cells[atom.source_id]
            if not cell['free_vertices'] or not free_on_side(
                cell, atom, model.probe, cut, sign, axis=axis
            ):
                continue
            # The center or its projection must supply a strictly inside
            # point in this atom's own cell. Strict straddling in a solid
            # cell gives a wall patch. A single tangency never suffices.
            if distance < 0:
                p = point([cut if i == axis else v for i, v in enumerate(atom.center)])
                if any(
                    _squared(a.center, p) <= distance**2
                    for a in model.atoms
                    if a != atom
                ):
                    raise ArithmeticError(
                        'Unresolved interior point for a clipped wall'
                    )
            ids.append(atom.source_id)
        indices[side] = ids
    if set(indices['course'] + indices['recess']) != {
        i for i, c in cells.items() if c['free_vertices']
    }:
        raise ArithmeticError('The two sides lost a wall atom')
    return indices


def reference(probe: F) -> dict:
    """Check the whole model and each independently bounded distal inventory."""
    return _reference(
        fixture('terminal', probe), positions(), distal_box, axis=0, case='terminal'
    )


def _reference(model, anchors, crop, *, axis, case, proof=None):
    if proof is None:
        proof = topology_certificate(model)
    probe = model.probe
    full, _ = _measure_with_context(model, anchors, REQUEST, proof=proof)
    opened = probe < H / 2
    loc = full['locations']
    course = loc['middle']['region']
    core = loc['recess']['region']
    mouth = loc['exit_middle']['opening']
    if (
        None in (course, core, mouth)
        or full['regions'] != len({course, core})
        or (course == core) != opened
        or loc['neck']['free'] != opened
        or full['openings'] != 1
        or full['incidence'][course] != [mouth]
        or any(
            loc[k]['region'] != course or loc['exit_' + k]['opening'] != mouth
            for k in ('west', 'middle', 'east')
        )
    ):
        raise ArithmeticError(f'Unexpected {case} inventory {full}')
    slices = {}
    for name in PLANES if opened else ('neck',):
        gate = anchors[name]
        cut = gate[axis]
        row = {
            ('x_nm', 'y_nm')[axis]: str(cut),
            'wall_atoms': walls(model, proof, cut, axis=axis),
        }
        if opened:
            box = crop(model, cut)
            distal, _ = _measure_with_context(
                box, dict(gate=gate, recess=anchors['recess']), REQUEST
            )
            if (
                distal['regions'] != 1
                or distal['openings'] != 1
                or distal['locations']['gate']['opening'] is None
                or not distal['locations']['recess']['free']
            ):
                raise ArithmeticError(
                    'The clipped box must connect to the artificial cap alone'
                )
            row['distal'] = distal
        slices[name] = row
    return dict(
        schema=f'topomt.benchlab.{case}-reference/1',
        protocol_sha256=PROTOCOL,
        probe_nm=str(probe),
        full=full,
        proof=proof,
        slices=slices,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('probe_nm', type=F, choices=PROBES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, reference(args.probe_nm))
