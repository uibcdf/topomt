"""Sweep a known separator whose horizontal position changes with height."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab import displaced_separator as displaced
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab import raised_wall_pass as raised
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import contains
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData

INPUT = 'ebcea4aa1e9d3226b8ff7039bbf542d2a1188716632870c77145428f871470e4'
PROTOCOL = '9edc51440e32ba454fd65473ff51d8187109d3f63af7dda002ac5a64c0e62dd0'
REFERENCE = '65429ddc82b01421c95beff615ba7dc9669e0009a849998d6937b3401c538e97'
PLANNED_STATES = {
    'reclosing': overhang.REGISTERED_STATES,
    'overlapping': (False, True, True, True, True),
}
CONTACTS = (((6, 7), True), ((6, 17), False), ((5, 6), True))
DIAGNOSTIC_HEIGHTS = (F(75, 256), F(77, 256))
Plane = tuple[F, F]


def fixture(name: str) -> tuple[Model, dict, tuple[F, F], Plane]:
    """Shear only the original wall sites in x as a function of height."""
    model, cfg, ends, offset = displaced.fixture()
    raw = json.loads(_read('inclined_overhang_input_v1.json', INPUT))
    _read('inclined_overhang_protocol.md', PROTOCOL)
    if model.source_sha256 != raw['base_input_sha256']:
        raise ValueError('The inclined wall needs the original displaced fixture')
    lean = F(raw['column_leans'][name])
    atoms = tuple(
        replace(a, center=point((offset - lean * a.center[2], *a.center[1:])))
        if a.center[0] == offset
        else a
        for a in model.atoms
    )
    if not set(model.domain.vertices) <= {a.center for a in atoms} or not all(
        contains(model.domain, a.center) for a in atoms
    ):
        raise ArithmeticError('The inclined wall changed the center hull')
    return replace(model, atoms=atoms, source_sha256=INPUT), cfg, ends, (offset, lean)


def _event(model: Model, plane: Plane, pair: tuple[int, int], upper: bool) -> list[str]:
    """Eliminate y between the two independent sphere sections."""
    offset, lean = plane
    sites = {a.source_id: a for a in model.atoms}
    a, b = (sites[i] for i in pair)
    if any(s.center[0] + lean * s.center[2] != offset for s in (a, b)):
        raise ValueError('The reference events require centers on the plane')
    dy, dz = b.center[1] - a.center[1], b.center[2] - a.center[2]
    weight = 1 + lean**2
    r, s = a.radius + model.probe, b.radius + model.probe
    slope = -weight * dz / dy
    intercept = (dy**2 + weight * dz**2 + r**2 - s**2) / (2 * dy)
    aa, bb, cc = slope**2 + weight, slope * intercept, intercept**2 - r**2
    root = _sqrt(bb**2 - aa * cc, 128)
    z = _exact(a.center[2]) + (_exact(1 if upper else -1) * root - _exact(bb)) / _exact(
        aa
    )
    return [str(z.lower), str(z.upper)]


def _plane_record(plane: Plane) -> dict[str, str]:
    offset, lean = plane
    return dict(x_at_zero_nm=str(offset), lean=str(lean))


def reference() -> dict:
    """Check both event orders and the exact slab and cap connectivity."""
    rows = {}
    for name, states in PLANNED_STATES.items():
        model, cfg, ends, plane = fixture(name)
        heights, width = cfg['reference_heights_nm'], cfg['slab_half_width_nm']
        slabs = [
            displaced._check_volume(
                overhang._span(model, z - width, z + width), ends, z
            )
            for z in heights
        ]
        z = heights[2]
        cap = displaced._check_volume(overhang._span(model, F(0), z), ends, z)
        events = [_event(model, plane, pair, upper) for pair, upper in CONTACTS]
        first, closes, opens = [tuple(map(F, entry)) for entry in events]
        expected_order = (
            first[1] < closes[0] and closes[1] < opens[0]
            if name == 'reclosing'
            else first[1] < opens[0] and opens[1] < closes[0]
        )
        if not expected_order or not cap['connected']:
            raise ArithmeticError(
                f'The independent model differs from the protocol for {name}'
            )
        rows[name] = dict(
            model_sha256=model.digest,
            plane=_plane_record(plane),
            contacts_nm=events,
            northern_reclosure_contacts_nm=[
                _event(model, plane, (7, 17), upper) for upper in (False, True)
            ]
            if name == 'reclosing'
            else [],
            slabs=slabs,
            capped_at_third_height=cap,
            planned_slice_states=list(states),
            diagnostic_slabs=[
                displaced._check_volume(
                    overhang._span(model, h - width, h + width), ends, h
                )
                for h in DIAGNOSTIC_HEIGHTS
            ],
        )
    return dict(protocol_sha256=PROTOCOL, models=rows)


def read_reference() -> dict:
    """Read the independently checked reference for both wall leans."""
    return json.loads(
        gzip.decompress(_read('inclined_overhang_reference_v1.json.gz', REFERENCE))
    )


def _circles(model: Model, plane: Plane, window: tuple[F, F]) -> list[overhang.Circle]:
    offset, lean = plane
    weight = 1 + lean**2
    low, high = window
    circles = []
    for a in model.atoms:
        x, y, z = a.center
        distance = x + lean * z - offset
        radius2 = (a.radius + model.probe) ** 2 - distance**2 / weight
        projected_z = z - lean * distance / weight
        if radius2 >= weight * max(low - projected_z, F(0), projected_z - high) ** 2:
            circles.append(overhang.Circle(a.source_id, y, projected_z, radius2))
    return circles


def _matches(interval: list[str], reference_interval: list[str]) -> bool:
    a, b = map(F, interval)
    c, d = map(F, reference_interval)
    return max(a, c) <= min(b, d)


def _schedule(model: Model, cfg: dict, ends: tuple[F, F], plane: Plane) -> dict:
    offset, lean = plane
    domain = model.domain
    window = cfg['window_nm']
    if not isinstance(domain, Box) or any(
        not domain.lower[0] < ends[0] < offset - lean * z < ends[1] < domain.upper[0]
        for z in window
    ):
        raise ValueError('The inclined plane must span the box between the witnesses')
    return overhang._sweep_circles(
        _circles(model, plane, window),
        domain.lower[1],
        domain.upper[1],
        *window,
        height_metric2=1 + lean**2,
    )


def _check_schedule(schedule: dict, ref: dict) -> list:
    extra = ref['northern_reclosure_contacts_nm']
    pairs = [pair for pair, _ in CONTACTS] + [(7, 17)] * len(extra)
    for pair, expected in zip(pairs, ref['contacts_nm'] + extra, strict=True):
        if not any(
            _matches(row['height_nm'], expected)
            and any(item['atoms'] == list(pair) for item in row['contributors'])
            for row in schedule['events']
        ):
            raise ArithmeticError(f'The sweep missed the independent contact of {pair}')
    closures = list(displaced._reclosures(schedule))
    if extra:
        (closed,) = closures
        if not (
            _matches(closed['closes_nm'], extra[0])
            and _matches(closed['opens_nm'], extra[1])
        ):
            raise ArithmeticError('The sweep resolved a different closed interval')
    elif closures:
        raise ArithmeticError('The northern and southern openings must overlap')
    return closures


def _section_row(model, atlas, ends, plane, z, gaps):
    offset, lean = plane
    return _section_membership(
        model, atlas, ends, z, [(offset - lean * z, y) for y in gaps]
    )


def _section_membership(model, atlas, ends, z, witnesses):
    positions = [(x, F(0)) for x in ends] + witnesses
    a, b, *pieces = raised._on_slice(
        model, atlas, raised._section(model, atlas, z), positions, z
    )
    through = [i for i, piece in enumerate(pieces) if a == b == piece]
    if a == b and not through:
        raise ArithmeticError('A connected section has no corresponding plane aperture')
    return dict(
        height_nm=str(z),
        connected=a == b,
        endpoint_pieces=[a, b],
        gap_pieces=pieces,
        through_gap_indices=through,
    )


def _native_bands(model, atlas, ends, plane, schedule):
    return [
        _section_row(
            model,
            atlas,
            ends,
            plane,
            F(row['height_nm']),
            list(map(F, row['witnesses_y_nm'])),
        )
        for row in schedule['bands']
    ]


def _native_sections(
    model: Model, cfg: dict, ends: tuple[F, F], plane: Plane, schedule: dict, ref: dict
) -> dict:
    domain = model.domain
    assert isinstance(domain, Box)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    _, lean = plane
    circles = _circles(model, plane, cfg['window_nm'])

    def compare(slab: dict) -> dict:
        z = F(slab['height_nm'])
        row = _section_row(
            model,
            atlas,
            ends,
            plane,
            z,
            overhang._gap_witnesses(
                circles,
                z,
                domain.lower[1],
                domain.upper[1],
                height_metric2=1 + lean**2,
            ),
        )
        if row['connected'] != slab['connected']:
            raise ArithmeticError(
                'The native section differs from the independent slab'
            )
        return row

    return dict(
        native_bands=_native_bands(model, atlas, ends, plane, schedule),
        registered=[compare(slab) for slab in ref['slabs']],
        diagnostic=[compare(slab) for slab in ref['diagnostic_slabs']],
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Compare the supplied-plane sweep and native sections with the reference."""
    rows = {}
    for name in PLANNED_STATES:
        model, cfg, ends, plane = fixture(name)
        expected = ref['models'][name]
        if (
            ref['protocol_sha256'] != PROTOCOL
            or expected['model_sha256'] != model.digest
        ):
            raise ValueError(
                'The independent reference belongs to a different inclined model'
            )
        schedule = _schedule(model, cfg, ends, plane)
        closures = _check_schedule(schedule, expected)
        section_results = _native_sections(model, cfg, ends, plane, schedule, expected)
        topo = _topography_from_dfnd_result(
            None, *native_result(model, backend=backend)
        )
        data = getattr(topo, 'dfnd', None)
        if not isinstance(data, DFNDData):
            raise ArithmeticError('The experiment requires a captured DFN')
        _check_model(data, model)
        z = F(expected['capped_at_third_height']['height_nm'])
        a, b = [puw.quantity([x, 0, z], 'nm') for x in ends]
        route = topo.get_point_passage(a, b, backend=backend)
        if route['status'] != 'connected':
            raise ArithmeticError('The witnesses must share a finite DFN route')
        rows[name] = dict(
            plane=_plane_record(plane),
            schedule=schedule,
            closures=closures,
            **section_results,
            full_passage=dict(status=route['status'], route=route['route']),
            source_attribution=data.attribution,
        )
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    _write(
        args.output,
        reference()
        if args.stage == 'reference'
        else observe(read_reference(), backend=args.backend),
    )
