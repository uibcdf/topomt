"""Check four matched necks and measure connected central free volumes."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab.atomic_junction_reference import DIGESTS, LAB, atomic_fixture
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.edge_volume import edge_volume_proposal
from devtools.reference_validator.model import Box, Model, decode_scalar, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import verify
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest

CASE = LAB / 'chamber_with_four_windows'
INPUT_SHA = 'af76cb98082e0ba24a3e8bf1b4d242a5f51f3c3be1a3dcab14992fd86899da6c'
PROTOCOL_SHA = '3308225c08fdea96f5ed53ac45af0a43611885e7aa75f902392cf681175d8ff7'
REFERENCE_SHA = '27f9aa178cecf3d847327b718f84732d2d1a83f9cf216e8aa17eead56ac26170'
STATES = ('crossing', 'chamber')


def spec() -> dict:
    """Read the frozen perturbation, probe series and matched source identity."""
    raw = (CASE / 'input_v1.json').read_bytes()
    if (
        sha256(raw).hexdigest() != INPUT_SHA
        or sha256((CASE / 'protocol.md').read_bytes()).hexdigest() != PROTOCOL_SHA
    ):
        raise ValueError('The registered input or the protocol has changed')
    cfg = json.loads(raw)
    if cfg['parent_input_sha256'] != DIGESTS[cfg['parent_case']]:
        raise ValueError('The matched crossing must use the registered atomic input')
    return cfg


def fixture(state: str, probe_nm: float | Fraction) -> Model:
    """Receive one full-hull model, preserving the original source atom IDs."""
    cfg = spec()
    model, parent, _ = atomic_fixture(cfg['parent_case'])
    model = replace(model, probe=Fraction(probe_nm))
    if state == 'crossing':
        return model
    if state != 'chamber':
        raise ValueError(f'Unknown gate state {state}')
    h = Fraction(parent['spacing_nm'])
    caps = {point([i * h for i in site]) for site in cfg['cap_sites_lattice']}
    if not caps <= {a.center for a in model.atoms}:
        raise ValueError('Missing registered cap atoms')
    small = Fraction(cfg['chamber_cap_radius_nm'])
    return replace(
        model,
        atoms=tuple(
            replace(a, radius=small) if a.center in caps else a for a in model.atoms
        ),
        source_sha256=INPUT_SHA,
    )


def registration() -> tuple[Box, dict, dict]:
    """Return the central box and independent exterior and neck landmarks in nm."""
    cfg = spec()
    model, parent, _ = atomic_fixture(cfg['parent_case'])
    assert isinstance(model.domain, Box)
    h = Fraction(parent['spacing_nm'])
    k = h * cfg['neck_offset_lattice']
    box = Box(
        point((-k, -k, model.domain.lower[2])), point((k, k, model.domain.upper[2]))
    )
    origin = point([i * h for i in cfg['center_lattice']])
    tips = {n: point([i * h for i in s]) for n, s in parent['mouth_centers'].items()}
    necks = {
        n: point([k * ((v > 0) - (v < 0)) for v in pos]) for n, pos in tips.items()
    }
    return box, {'center': origin, **tips}, {'center': origin, **necks}


def geometry(state: str) -> dict:
    """Check full neck-plane coverage and the strict continuous axial fit interval."""
    _, parent, _ = atomic_fixture(spec()['parent_case'])
    h, radius = map(Fraction, (parent['spacing_nm'], parent['atom_radius_nm']))
    model = fixture(state, 0)
    _, tips, necks = registration()
    origin = tips['center']
    atoms = {a.center: a.radius for a in model.atoms}
    half = parent['half_grid']
    closure = h - radius
    for name, neck in necks.items():
        if name == 'center':
            continue
        axis = next(i for i in range(2) if neck[i])
        plane = product(
            *(
                range(-s, s + 1) if i != axis else [int(neck[i] / h)]
                for i, s in enumerate(half)
            )
        )
        for site in plane:
            pos = point([v * h for v in site])
            if (pos == neck and pos in atoms) or (
                pos != neck and atoms.get(pos) != radius
            ):
                raise ValueError(
                    'The neck plane needs complete tiles and one axial vacancy'
                )
        # The nearest point on this closed axis segment is its coordinate projection.
        for p, a in atoms.items():
            stop = tips[name][axis]
            foot = list(origin)
            foot[axis] = min(max(p[axis], min(0, stop)), max(0, stop))
            if _squared(p, point(foot)) < (a + closure) ** 2:
                raise ValueError(
                    'An expanded atom obstructs the axis before neck closure'
                )
    contact = h - atoms[point((0, 0, h))]
    margins = [_squared(p, origin) - (a + contact) ** 2 for p, a in atoms.items()]
    if min(margins) != 0:
        raise ValueError('The central first-contact radius requires a supporting atom')
    return dict(neck_closure_nm=str(closure), center_contact_nm=str(contact))


def _measure(model, anchors, request=None, *, proof=None):
    return _measure_with_context(model, anchors, request, proof=proof)[0]


def _measure_with_context(model, anchors, request=None, *, proof=None, bits=64):
    """Check the volume and retain its topology for in-process point queries."""
    if proof is None:
        proof = topology_certificate(model)
    checked = CheckedTopology(model, proof)
    query = checked.query_anchors(anchors=anchors, pairs=[])
    receipt = checked.result
    row = dict(
        model_sha256=model.digest,
        topology_sha256=query['topology_certificate_sha256'],
        regions=receipt['n_components'],
        openings=receipt['n_boundary_patches'],
        locations={
            n: dict(
                free=v['point_state'] == 'free',
                region=v['region_id'],
                opening=v['boundary_patch_id'],
            )
            for n, v in query['locations'].items()
        },
        incidence={
            str(r['region_id']): r['boundary_patch_ids'] for r in receipt['regions']
        },
    )
    if request is None:
        return row, checked
    volume = verify(model, edge_volume_proposal(model, proof, request, bits=bits))
    if (
        volume['precision_status'] != 'resolved'
        or volume['per_region_volume_status'] != 'resolved'
    ):
        raise ValueError('The central component-volume bounds remain unresolved')

    def bounds(lower, upper):
        pair = _bounds(decode_scalar(lower), decode_scalar(upper))
        if not request.satisfied(*map(Fraction, pair)):
            raise ArithmeticError(
                'Stored component volume exceeds the registered precision'
            )
        return pair

    row.update(
        volume_certificate_sha256=volume['certificate_sha256'],
        volume_nm3=bounds(volume['volume_lower'], volume['volume_upper']),
        components=[
            dict(id=r['region_id'], volume_nm3=bounds(r['lower'], r['upper']))
            for r in volume['regions']
        ],
    )
    return row, checked


def reference(state: str, probe_nm: float) -> dict:
    """Certify the hull and clipped box and retain every connected volume."""
    return measure_model(fixture(state, probe_nm))


def measure_model(model: Model) -> dict:
    """Measure the registered hull, necks and central box of one supplied model."""
    box, tips, necks = registration()
    request = VolumeRequest(absolute_nm3=Fraction(spec()['absolute_volume_width_nm3']))
    return dict(
        probe_nm=float(model.probe),
        hull=_measure(model, tips),
        central=_measure(replace(model, domain=box), necks, request),
        axial_paths={
            n: segment_is_free(model, tips['center'], p)
            for n, p in tips.items()
            if n != 'center'
        },
    )


def study() -> dict:
    """Replay all registered reference profiles independently of DFND."""
    return dict(
        schema='topomt.benchlab.four-window-reference/1',
        input_sha256=INPUT_SHA,
        protocol_sha256=PROTOCOL_SHA,
        unit='nm**3',
        geometry={s: geometry(s) for s in STATES},
        profiles={
            s: [reference(s, r) for r in spec()['probe_radii_nm']] for s in STATES
        },
    )


def extinction() -> dict:
    """Bisect the survival of any central free volume using checked all-atom topology."""
    raw = (CASE / 'reference_v1.json').read_bytes()
    if sha256(raw).hexdigest() != REFERENCE_SHA:
        raise ValueError('Extinction refinement requires the fixed eight-radius sweep')
    profiles = {}
    box, _, _ = registration()
    width = Fraction(1, 100_000)
    for state, rows in json.loads(raw)['profiles'].items():
        occupied = max(
            (r for r in rows if r['central']['regions']), key=lambda r: r['probe_nm']
        )
        empty = min(
            (r for r in rows if not r['central']['regions']),
            key=lambda r: r['probe_nm'],
        )
        low, high = map(Fraction, (occupied['probe_nm'], empty['probe_nm']))
        if not low < high:
            raise ValueError(
                'A decreasing free set must have an occupied-to-empty bracket'
            )
        cuts = [
            dict(
                probe_nm=str(Fraction(r['probe_nm'])),
                regions=r['central']['regions'],
                topology_sha256=r['central']['topology_sha256'],
            )
            for r in (occupied, empty)
        ]
        model = replace(fixture(state, low), domain=box)
        while high - low > width:
            mid = (high + low) / 2
            trial = replace(model, probe=mid)
            receipt = verify(trial, topology_certificate(trial))
            count = receipt['n_components']
            cuts.append(
                dict(
                    probe_nm=str(mid),
                    regions=count,
                    topology_sha256=receipt['certificate_sha256'],
                )
            )
            if count:
                low = mid
            else:
                high = mid
        profiles[state] = dict(critical_radius_nm=[str(low), str(high)], cuts=cuts)
    return dict(
        schema='topomt.benchlab.four-window-extinction/1',
        reference_sha256=REFERENCE_SHA,
        maximum_width_nm=str(width),
        profiles=profiles,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--extinction', action='store_true')
    args = parser.parse_args()
    result = extinction() if args.extinction else study()
    args.output.write_text(json.dumps(result, sort_keys=True, indent=1) + '\n')
