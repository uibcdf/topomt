"""Recover a vertical separator orientation from the native wall supports."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm
from pathlib import Path
from typing import Literal

from devtools.benchlab import displaced_separator as displaced
from devtools.benchlab import interior_wall_join as detached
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

INPUT = 'cdb421e3b029688a50d688c8b0e7b283be3b2948eacc93c2be48e3545284e0f8'
PROTOCOL = '80efef45e3bfb066bd101da3e226341d7097dc327e38028b81c5e71a57020c84'
REFERENCE = '41b7424f6b0cdd41ec5d2b69633538f4799861e46d66c552d4531ad7a04bf5c9'
Plane = tuple[int, int, F]
Anchors = tuple[tuple[F, F], tuple[F, F]]


def _normal(x: F, y: F) -> tuple[int, int]:
    scale = lcm(x.denominator, y.denominator)
    a, b = int(x * scale), int(y * scale)
    divisor = gcd(a, b)
    if not divisor:
        raise ValueError('The plane needs a nonzero normal')
    if a < 0 or (a == 0 and b < 0):
        divisor = -divisor
    return a // divisor, b // divisor


def fixture() -> tuple[Model, dict, tuple[F, F], Plane]:
    """Shear the column, retaining all other sites in their original frame."""
    model, cfg, ends, origin = displaced.fixture()
    raw = json.loads(_read('oblique_separator_input_v1.json', INPUT))
    _read('oblique_separator_protocol.md', PROTOCOL)
    if model.source_sha256 != raw['base_input_sha256']:
        raise ValueError('The tilted wall needs the displaced separator fixture')
    shear = F(raw['column_horizontal_shear'])
    atoms = tuple(
        replace(a, center=point((origin - shear * a.center[1], *a.center[1:])))
        if a.center[0] == origin
        else a
        for a in model.atoms
    )
    if not set(model.domain.vertices) <= {a.center for a in atoms} or any(
        not contains(model.domain, a.center) for a in atoms
    ):
        raise ArithmeticError('The local shear changed the center hull')
    nx, ny = _normal(F(1), shear)
    return (
        replace(model, atoms=atoms, source_sha256=INPUT),
        cfg,
        ends,
        (nx, ny, nx * origin),
    )


def _plane_record(plane):
    nx, ny, offset = plane
    return dict(normal=[nx, ny], offset_nm=str(offset))


def _reference_event(model, plane, atoms, upper):
    """Eliminate the horizontal coordinate from the two circle equations."""
    sites = {a.source_id: a for a in model.atoms}
    a, b = [sites[i] for i in atoms]
    nx, ny, offset = plane
    if any(nx * s.center[0] + ny * s.center[1] != offset for s in (a, b)):
        raise ValueError('The reference spheres must lie on the prescribed plane')
    dy, dz = b.center[1] - a.center[1], b.center[2] - a.center[2]
    metric2 = 1 + F(ny, nx) ** 2
    r, s = a.radius + model.probe, b.radius + model.probe
    slope = -dz / (metric2 * dy)
    intercept = (metric2 * dy**2 + dz**2 + r**2 - s**2) / (2 * metric2 * dy)
    aa, bb, cc = (
        1 + metric2 * slope**2,
        metric2 * slope * intercept,
        metric2 * intercept**2 - r * r,
    )
    z = _exact(a.center[2]) + (
        _exact(1 if upper else -1) * _sqrt(bb * bb - aa * cc, 128) - _exact(bb)
    ) / _exact(aa)
    return [str(z.lower), str(z.upper)]


def reference() -> dict:
    """Check the oblique column geometry and the exact spatial connectivity."""
    model, cfg, ends, plane = fixture()
    transitions = [
        _reference_event(model, plane, atoms, upper)
        for atoms, upper in (
            ((6, 7), True),
            ((6, 17), False),
            ((5, 6), True),
        )
    ]
    width = cfg['slab_half_width_nm']
    slabs = [
        displaced._check_volume(overhang._span(model, z - width, z + width), ends, z)
        for z in cfg['reference_heights_nm']
    ]
    closure = cfg['reference_heights_nm'][2]
    capped = displaced._check_volume(
        overhang._span(model, F(0), closure), ends, closure
    )
    if (
        tuple(r['connected'] for r in slabs) != overhang.REGISTERED_STATES
        or not capped['connected']
    ):
        raise ArithmeticError(
            'The independent model disagrees with the intended oblique control'
        )
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        plane=_plane_record(plane),
        transition_heights_nm=transitions,
        slabs=slabs,
        capped_at_closure=capped,
    )


def read_reference() -> dict:
    """Read the independently checked reference and its model identity."""
    return json.loads(
        gzip.decompress(_read('oblique_separator_reference_v1.json.gz', REFERENCE))
    )


def _coordinates(plane: Plane) -> tuple[tuple[F, F], tuple[int, int], int]:
    nx, ny, offset = plane
    metric2 = nx * nx + ny * ny
    return (F(nx) * offset / metric2, F(ny) * offset / metric2), (-ny, nx), metric2


def _footprint(domain, base, tangent):
    limits = []
    for lo, hi, b, d in zip(
        domain.lower[:2], domain.upper[:2], base, tangent, strict=True
    ):
        if d:
            limits.append(sorted(((lo - b) / d, (hi - b) / d)))
        elif not lo <= b <= hi:
            raise ValueError('The proposed plane misses the footprint')
    low, high = max(r[0] for r in limits), min(r[1] for r in limits)
    if low >= high:
        raise ValueError('The proposed plane has no transverse footprint')
    return low, high


def _circles(model, plane, window):
    nx, ny, offset = plane
    _, tangent, metric2 = _coordinates(plane)
    low, high = window
    result = []
    for a in model.atoms:
        x, y, z = a.center
        radius2 = (a.radius + model.probe) ** 2 - (
            nx * x + ny * y - offset
        ) ** 2 / metric2
        if radius2 >= max(low - z, F(0), z - high) ** 2:
            result.append(
                overhang.Circle(
                    a.source_id, (tangent[0] * x + tangent[1] * y) / metric2, z, radius2
                )
            )
    return result


def _schedule(model, plane, window):
    base, tangent, metric2 = _coordinates(plane)
    left, right = _footprint(model.domain, base, tangent)
    return overhang._sweep_circles(
        _circles(model, plane, window),
        left,
        right,
        *window,
        metric2=metric2,
        witness_field='witnesses_t_nm',
    )


def _slice(model, atlas, anchors, plane, height, gaps):
    base, tangent, _ = _coordinates(plane)
    witnesses = [
        tuple(b + d * t for b, d in zip(base, tangent, strict=True)) for t in gaps
    ]
    positions = [*anchors, *witnesses]
    items = raised._on_slice(
        model, atlas, raised._section(model, atlas, height), positions, height
    )
    connected = items[0] == items[1]
    if connected != bool(gaps) or (connected and len(set(items)) != 1):
        raise ArithmeticError(
            'The separator gaps do not match the native sectional pieces'
        )
    return dict(
        height_nm=str(height),
        connected=connected,
        endpoint_pieces=items[:2],
        gap_pieces=items[2:],
    )


def _wall_sites(model, wall, window):
    low, high = window
    return [
        site
        for site in model.atoms
        if (
            low < site.center[2] + site.radius + model.probe
            and site.center[2] - site.radius - model.probe < high
            and site.source_id in wall
            and puw.get_value(
                wall[site.source_id]['wall']['interval'][0], to_unit='nm**2'
            )
            > 0
        )
    ]


def _propose(model, topo, anchors: Anchors, window):
    (ax, ay), (bx, by) = anchors
    nx, ny = _normal(bx - ax, by - ay)
    bisector = nx, ny, (nx * (ax + bx) + ny * (ay + by)) / 2
    choices: dict[Plane, list] = defaultdict(list)
    choices[bisector].append('anchor_bisector')
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    wall = topo.get_feature_wall_areas(parent.feature_id)['atoms']
    sites = _wall_sites(model, wall, window)
    for left, right in combinations(sites, 2):
        x, y = left.center[:2]
        vx, vy = right.center[:2]
        if (x, y) == (vx, vy):
            continue
        nx, ny = _normal(vy - y, x - vx)
        offset = nx * x + ny * y
        a, b = sorted((nx * ax + ny * ay, nx * bx + ny * by))
        if a < offset < b:
            choices[(nx, ny, offset)].append([left.source_id, right.source_id])
    return choices


def _score(model, atlas, anchors, plane, origins, window):
    row = dict(_plane_record(plane), origins=origins)
    try:
        schedule = _schedule(model, plane, window)
        closures = list(displaced._reclosures(schedule))
        if not closures:
            return dict(row, status='no_reclosure')
        slices = [
            _slice(
                model,
                atlas,
                anchors,
                plane,
                F(b['height_nm']),
                list(map(F, b['witnesses_t_nm'])),
            )
            for b in schedule['bands']
        ]
    except (ArithmeticError, ValueError) as error:
        return dict(row, status='unresolved', reason=str(error))
    return dict(
        row,
        status='verified',
        schedule=schedule,
        closures=closures,
        native_bands=slices,
    )


def select(
    model: Model,
    anchors: Anchors,
    window: tuple[F, F],
    *,
    backend: Literal['python', 'rust'],
) -> dict:
    """Rank verified vertical planes proposed by the wall atoms of a native DFN."""
    if not isinstance(model.domain, Box):
        raise ValueError('The selector needs a rectangular footprint')
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('The selector needs a finite strict graph')
    _check_model(data, model)
    a, b = [puw.quantity([x, y, sum(window) / 2], 'nm') for x, y in anchors]
    route = topo.get_point_passage(a, b, backend=backend)
    if route['status'] != 'connected':
        raise ValueError('The anchors must belong to one native finite component')
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    rows = [
        _score(model, atlas, anchors, plane, origins, window)
        for plane, origins in sorted(_propose(model, topo, anchors, window).items())
    ]
    verified = [r for r in rows if r['status'] == 'verified']
    lower = max(
        (F(c['width_nm'][0]) for r in verified for c in r['closures']), default=F(0)
    )
    selected = [
        r for r in verified if max(F(c['width_nm'][1]) for c in r['closures']) >= lower
    ]
    return dict(
        status='resolved'
        if len(selected) == 1
        else 'ambiguous'
        if selected
        else 'unresolved',
        finite_route=dict(status=route['status'], route=route['route']),
        selected=selected,
        proposals=rows,
        source_attribution=data.attribution,
    )


def _registered(model, cfg, anchors, plane, ref):
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    base, tangent, metric2 = _coordinates(plane)
    left, right = _footprint(model.domain, base, tangent)
    circles = _circles(model, plane, cfg['window_nm'])
    rows = []
    for height, slab in zip(cfg['reference_heights_nm'], ref['slabs'], strict=True):
        gaps = overhang._gap_witnesses(circles, height, left, right, metric2)
        row = _slice(model, atlas, anchors, plane, height, gaps)
        if (
            row['connected'] != slab['connected']
            or row['height_nm'] != slab['height_nm']
        ):
            raise ArithmeticError(
                'The oblique separator does not match the independent slab'
            )
        rows.append(row)
    return rows


def _transition_heights(chosen: dict) -> list[list[str]]:
    schedule = chosen['schedule']
    first = next(i for i, band in enumerate(schedule['bands']) if band['gap_count'])
    if first == 0:
        raise ArithmeticError('The first opening is outside the open sweep window')
    (closure,) = chosen['closures']
    return [
        schedule['events'][first - 1]['height_nm'],
        closure['closes_nm'],
        closure['opens_nm'],
    ]


def _transitions_agree(chosen: dict, reference: list[list[str]]) -> bool:
    return all(
        max(F(a[0]), F(b[0])) <= min(F(a[1]), F(b[1]))
        for a, b in zip(_transition_heights(chosen), reference, strict=True)
    )


def _on_midline(ends: tuple[F, F]) -> Anchors:
    a, b = ends
    return (a, F(0)), (b, F(0))


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Check the blind orientation and events against the held-out model."""
    model, cfg, ends, expected = fixture()
    window = cfg['window_nm']
    anchors = _on_midline(ends)
    row = select(model, anchors, window, backend=backend)
    if row['status'] != 'resolved':
        raise ArithmeticError('The oblique control did not resolve one plane')
    (chosen,) = row['selected']
    plane = (*chosen['normal'], F(chosen['offset_nm']))
    if (
        plane != expected
        or _plane_record(plane) != ref['plane']
        or model.digest != ref['model_sha256']
        or PROTOCOL != ref['protocol_sha256']
        or not _transitions_agree(chosen, ref['transition_heights_nm'])
    ):
        raise ArithmeticError(
            'The selected orientation or transition differs from the reference'
        )
    axial, _, _, _ = displaced.fixture()
    banks, _, _ = detached.fixture()
    unit = cfg['unit_nm']
    return dict(
        oblique=row,
        registered=_registered(model, cfg, anchors, plane, ref),
        axial=select(axial, anchors, window, backend=backend),
        detached=select(
            banks, _on_midline((-5 * unit / 2, 5 * unit / 2)), window, backend=backend
        ),
    )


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
