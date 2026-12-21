"""Select a vertical separator from DFN walls and crossing witnesses."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path
from typing import Literal

from devtools.benchlab import interior_wall_join as detached
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData

INPUT = 'd78781de264553ed1e3e363fa4d3857eb01416d78a86610b0c69d6ff63de0174'
PROTOCOL = '3592fecf61f6d2ba303bdd6d467f5366166a381f468b4202eed0ca84d319af32'
REFERENCE = 'ea2ee7c87de36dc15651173f4880e1df569f958e0bffd14114bee5560d73ae76'


def fixture() -> tuple[Model, dict, tuple[F, F], F]:
    """Apply a local displacement retaining the original hull and reference window."""
    model, cfg = overhang.fixture()
    raw = json.loads(_read('displaced_separator_input_v1.json', INPUT))
    _read('displaced_separator_protocol.md', PROTOCOL)
    if raw['base_input_sha256'] != model.source_sha256:
        raise ValueError('The displaced wall requires the frozen overhang input')
    unit = F(cfg['unit_nm'])
    shift = F(raw['column_shift_lattice_units']) * unit
    drop = F(raw['overhang_drop_lattice_units']) * unit
    last = max(a.source_id for a in model.atoms)
    atoms = tuple(
        replace(
            a,
            center=point(
                (shift, a.center[1], a.center[2] - (drop if a.source_id == last else 0))
            ),
        )
        if a.center[0] == 0
        else a
        for a in model.atoms
    )
    if not set(model.domain.vertices) <= {a.center for a in atoms}:
        raise ArithmeticError('The displaced column changed the center hull')
    a, b = [unit * F(x) for x in raw['anchor_x_lattice_units']]
    return replace(model, atoms=atoms, source_sha256=INPUT), cfg, (a, b), shift


def _circle_height(model, pair, *, upper):
    """Solve a quadratic in height after eliminating y in two circle equations."""
    atoms = {a.source_id: a for a in model.atoms}
    a, b = [atoms[key] for key in pair]
    if a.center[0] != b.center[0]:
        raise ValueError('The reference needs two centers in the shifted plane')
    dy, dz = b.center[1] - a.center[1], b.center[2] - a.center[2]
    r, s = a.radius + model.probe, b.radius + model.probe
    slope, intercept = -dz / dy, (dy * dy + dz * dz + r * r - s * s) / (2 * dy)
    aa, bb, cc = 1 + slope * slope, slope * intercept, intercept * intercept - r * r
    disc = _sqrt(bb * bb - aa * cc, 128)
    z = _exact(a.center[2]) + (
        (_exact(1 if upper else -1) * disc) - _exact(bb)
    ) / _exact(aa)
    return [str(z.lower), str(z.upper)]


def _check_volume(model, ends, height):
    checked = CheckedTopology(model, topology_certificate(model))
    row = checked.query_anchors(
        anchors={
            name: point((x, 0, height))
            for name, x in zip(('left', 'right'), ends, strict=True)
        },
        pairs=[('left', 'right')],
    )
    return dict(
        height_nm=str(height),
        connected=row['pairs'][0]['connected'],
        inventory=[checked.result[k] for k in ('n_components', 'n_boundary_patches')],
        certificate_sha256=row['topology_certificate_sha256'],
    )


def reference() -> dict:
    """Evaluate the held-out plane and independently check the spatial links."""
    model, cfg, ends, plane = fixture()
    transitions = [
        _circle_height(model, pair, upper=upper)
        for pair, upper in (
            ((6, 7), True),
            ((6, 17), False),
            ((5, 6), True),
        )
    ]
    width = cfg['slab_half_width_nm']
    slabs = [
        _check_volume(overhang._span(model, z - width, z + width), ends, z)
        for z in cfg['reference_heights_nm']
    ]
    closure = cfg['reference_heights_nm'][2]
    capped = _check_volume(overhang._span(model, F(0), closure), ends, closure)
    original, _ = overhang.fixture()
    if (
        tuple(r['connected'] for r in slabs) != overhang.REGISTERED_STATES
        or not capped['connected']
        or F(transitions[1][1]) >= F(_circle_height(original, (6, 17), upper=False)[0])
        or transitions[2] != _circle_height(original, (5, 6), upper=True)
    ):
        raise ArithmeticError(
            'The displaced reference did not preserve the intended transfer'
        )
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        plane_nm=str(plane),
        transition_heights_nm=transitions,
        slabs=slabs,
        capped_at_closure=capped,
    )


def read_reference() -> dict:
    """Load the separately checked displaced reference."""
    return json.loads(
        gzip.decompress(_read('displaced_separator_reference_v1.json.gz', REFERENCE))
    )


def _proposals(model, topo, graph, route, ends, window):
    options: dict[F, list[str]] = defaultdict(list)
    left, right = ends
    options[(left + right) / 2].append('anchor_midpoint')
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    wall = topo.get_feature_wall_areas(parent.feature_id)['atoms']
    low, high = window
    for a in model.atoms:
        if (
            left < a.center[0] < right
            and a.center[2] + a.radius + model.probe > low
            and a.center[2] - a.radius - model.probe < high
            and a.source_id in wall
            and puw.get_value(wall[a.source_id]['wall']['interval'][0], to_unit='nm**2')
            > 0
        ):
            options[a.center[0]].append('wall_atom')
    patches = {p['id']: p for p in graph['patches']}
    for crossing in route['crossings']:
        for pid in crossing['patch_ids']:
            x = F(patches[pid]['witness_nm'][0])
            if left < x < right:
                options[x].append('crossing_witness')
    return options


def _reclosures(schedule):
    bands, events = schedule['bands'], schedule['events']
    for opened, group in groupby(
        enumerate(bands), key=lambda row: bool(row[1]['gap_count'])
    ):
        indices = [i for i, _ in group]
        a, b = indices[0], indices[-1]
        if not opened and a > 0 and b < len(bands) - 1:
            lo = list(map(F, events[a - 1]['height_nm']))
            hi = list(map(F, events[b]['height_nm']))
            yield dict(
                closes_nm=list(map(str, lo)),
                opens_nm=list(map(str, hi)),
                width_nm=[str(hi[0] - lo[1]), str(hi[1] - lo[0])],
            )


def _score(model, cfg, atlas, ends, plane, origins):
    row = dict(plane_nm=str(plane), origins=sorted(set(origins)))
    try:
        schedule = overhang.sweep(model, cfg, plane_nm=plane)
        closures = list(_reclosures(schedule))
        if not closures:
            return dict(row, status='no_reclosure')
        native = [
            overhang._native_row(
                model, atlas, ends, F(b['height_nm']), list(map(F, b['witnesses_y_nm']))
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
        native_bands=native,
    )


def select(
    model: Model,
    window: tuple[F, F],
    ends: tuple[F, F],
    *,
    backend: Literal['python', 'rust'],
) -> dict:
    """Compare axial plane proposals from the captured DFN on the given range."""
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('The selector requires a captured finite graph')
    graph = data.dfn.region_graph
    height = sum(window) / 2
    a, b = [puw.quantity([x, 0, height], 'nm') for x in ends]
    passage = topo.get_point_passage(a, b, backend=backend)
    if passage['status'] != 'connected':
        raise ValueError(
            'The selector requires two anchors in the same finite component'
        )
    route = passage['route']
    proposals = _proposals(model, topo, graph, route, ends, window)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    rows = [
        _score(model, dict(window_nm=window), atlas, ends, x, tags)
        for x, tags in sorted(proposals.items())
    ]
    verified = [r for r in rows if r['status'] == 'verified']
    best_lower = max(
        (F(c['width_nm'][0]) for r in verified for c in r['closures']), default=F(0)
    )
    selected = [
        r
        for r in verified
        if max(F(c['width_nm'][1]) for c in r['closures']) >= best_lower
    ]
    return dict(
        status='resolved'
        if len(selected) == 1
        else 'ambiguous'
        if selected
        else 'unresolved',
        midpoint_nm=str(sum(ends) / 2),
        finite_route=dict(status=passage['status'], route=route),
        selected=selected,
        proposals=rows,
        source_attribution=data.attribution,
    )


def _registered(model, cfg, ends, plane, ref):
    domain = model.domain
    assert isinstance(domain, Box)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    circles = overhang._circles(model, *cfg['window_nm'], plane)
    result = []
    for z, slab in zip(cfg['reference_heights_nm'], ref['slabs'], strict=True):
        gaps = overhang._gap_witnesses(circles, z, domain.lower[1], domain.upper[1])
        row = overhang._native_row(model, atlas, ends, z, gaps)
        if (
            row['height_nm'] != slab['height_nm']
            or row['connected'] != slab['connected']
        ):
            raise ArithmeticError(
                'The selected plane disagrees with the independent 3D slab'
            )
        result.append(row)
    return result


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Score the held-out position and events after the selector runs."""
    model, cfg, ends, _ = fixture()
    win = cfg['window_nm']
    found = select(model, win, ends, backend=backend)
    if found['status'] != 'resolved':
        raise ArithmeticError('The displaced selector did not return one plane')
    (selected,) = found['selected']
    plane = F(selected['plane_nm'])
    states = selected['schedule']['bands']
    first = next(i for i, r in enumerate(states) if r['gap_count'])
    (closure,) = selected['closures']
    heights = [
        selected['schedule']['events'][first - 1]['height_nm'],
        closure['closes_nm'],
        closure['opens_nm'],
    ]
    if (
        ref['model_sha256'] != model.digest
        or ref['protocol_sha256'] != PROTOCOL
        or plane != F(ref['plane_nm'])
        or any(
            max(F(a[0]), F(b[0])) > min(F(a[1]), F(b[1]))
            for a, b in zip(heights, ref['transition_heights_nm'], strict=True)
        )
    ):
        raise ArithmeticError(
            'The selected plane or its events differ from the independent reference'
        )
    original, _ = overhang.fixture()
    unit = cfg['unit_nm']
    banks, _, _ = detached.fixture()
    return dict(
        displaced=found,
        registered=_registered(model, cfg, ends, plane, ref),
        centered=select(original, win, (-unit, unit), backend=backend),
        detached=select(banks, win, (-5 * unit / 2, 5 * unit / 2), backend=backend),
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
