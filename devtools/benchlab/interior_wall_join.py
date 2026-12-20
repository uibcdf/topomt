"""Certify a wet interior connection between two disconnected wall banks."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from typing import Literal

from devtools.benchlab import surface_pass as base
from devtools.benchlab.aperture import Sections
from devtools.benchlab.corridor_path import measure, trace
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.surface_wall_sweep import _bind_pass, _births, _chart
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw
from topomt.dfnd._component_graph import _partition
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.data import DFNDData

INPUT = 'dedd55ee8acc876a6e1a5d09eefc75f53b95c049af53f300693ce09b31568410'
PROTOCOL = '75761d22df2324860f7c723d6e32b3798c4c2e7977e16b32b2be30c215654f54'
REFERENCE = '23e7c8270cb60501fe976d82952415166f071486686eee751bdf50613d3f3372'


def fixture() -> tuple[Model, dict, dict]:
    """Move the half floors apart while preserving both local basin geometries."""
    old, original = base.fixture()
    settings = json.loads(base._read('interior_only_input_v1.json', INPUT))
    base._read('interior_only_protocol.md', PROTOCOL)
    if settings['base_input_sha256'] != old.source_sha256:
        raise ValueError('The interior transfer needs the original symmetric floor')
    assert isinstance(old.domain, Box)
    step = F(original['lattice_unit_nm'])
    shift = step * F(settings['floor_half_shift_lattice_units'])
    centers = [
        (a, point((a.center[0] + sign * shift, *a.center[1:])))
        for level in (0, old.domain.upper[2])
        for sign in (-1, 1)
        for a in old.atoms
        if a.center[2] == level and sign * a.center[0] >= 0
    ]
    atoms = tuple(
        replace(old_atom, source_id=i, center=center)
        for i, (old_atom, center) in enumerate(centers)
    )
    domain = Box(
        point((old.domain.lower[0] - shift, *old.domain.lower[1:])),
        point((old.domain.upper[0] + shift, *old.domain.upper[1:])),
    )
    if not set(domain.vertices) <= {a.center for a in atoms}:
        raise ArithmeticError('The moved sites must still define the rectangular hull')
    return (
        replace(old, atoms=atoms, domain=domain, source_sha256=INPUT),
        original,
        settings,
    )


def _ball_groups(model: Model, thickness: F) -> list[list[int]]:
    if thickness < 0:
        raise ValueError('Wall-layer thickness must be nonnegative')
    links: dict[int, set[int]] = {a.source_id: set() for a in model.atoms}
    for a, b in combinations(model.atoms, 2):
        total_radius = a.radius + b.radius + 2 * (model.probe + thickness)
        if _squared(a.center, b.center) <= total_radius**2:
            links[a.source_id].add(b.source_id)
            links[b.source_id].add(a.source_id)
    return _partition(links, links)


def wall_separation(model: Model, start: set[int], end: set[int], thickness: F) -> dict:
    """Certify separation in a wall layer using closed-ball overlap components."""
    groups = _ball_groups(model, thickness)
    owners = {i: k for k, group in enumerate(groups) for i in group}
    if not start or not end or not (start | end) <= owners.keys():
        raise ValueError('Both endpoints need known supporting atoms')
    a, b = [{owners[i] for i in support} for support in (start, end)]
    return dict(
        thickness_nm=str(thickness),
        status='separate' if a.isdisjoint(b) else 'unresolved',
        endpoint_groups=[sorted(a), sorted(b)],
        ball_groups=groups,
    )


def _bank_chart(model, atoms):
    domain = model.domain
    assert isinstance(domain, Box)
    x, y = zip(*(a.center[:2] for a in atoms), strict=True)
    lo, hi = point((min(x), min(y), 0)), point((max(x), max(y), domain.upper[2]))
    selected = {a.source_id for a in atoms}
    upper = max(a.radius for a in atoms) + model.probe
    for a in model.atoms:
        if a.source_id in selected or a.center[2] - a.radius - model.probe > upper:
            continue
        distance2 = sum(
            max(0, low - coord, coord - high) ** 2
            for low, coord, high in zip(lo[:2], a.center[:2], hi[:2], strict=True)
        )
        if distance2 <= (a.radius + model.probe) ** 2:
            raise ValueError('An outside ball can interfere with the selected chart')
    return replace(model, atoms=tuple(atoms), domain=Box(lo, hi))


def banks(model: Model, positive_wall_atoms: set[int]) -> list[dict]:
    """Locate the lowest point on each of two supported floor-bank charts."""
    floor = {a.source_id: a for a in model.atoms if a.center[2] == 0}
    if not floor.keys() <= positive_wall_atoms:
        raise ValueError('Each floor site needs positive wall evidence')
    result = []
    for group in _ball_groups(model, F(0)):
        if not floor.keys() & group:
            continue
        if not floor.keys() >= set(group):
            raise ValueError('The wall does not separate into supported coplanar banks')
        atoms = [floor[i] for i in group]
        atlas, heights, edges = _chart(_bank_chart(model, atoms), atoms)
        births = _births(heights, edges)
        height, (xy0,) = births[0]
        if len(births) > 1 and height == births[1][0]:
            raise ValueError('The bank has multiple lowest basins')
        x, y = [F(v) / atlas.scale for v in xy0[:2]]
        h2, owners = base._floor_squared(model, x, y)
        if height != h2 or not set(owners) <= set(group):
            raise ArithmeticError('The inferred basin lies outside its wall bank')
        result.append(
            dict(xy_nm=[str(x), str(y)], limiting_atoms=owners, height2_nm2=str(height))
        )
    if len(result) != 2:
        raise ValueError('Expected two distinct floor banks')
    return sorted(result, key=lambda b: tuple(map(F, b['xy_nm'])))


def geometry(model: Model, original: dict, settings: dict) -> dict:
    """Independently certify an open dividing plane and construct a free route."""
    step = F(original['lattice_unit_nm'])
    half = F(settings['floor_half_shift_lattice_units']) + 1
    height = F(settings['route_height_lattice_units']) * step
    ends = [base._lifted(sign * half, 0, model, step, original)[0] for sign in (-1, 1)]
    plane_margin = min(abs(a.center[0]) - a.radius - model.probe for a in model.atoms)
    if plane_margin != step / 4:
        raise ArithmeticError(
            'The all-atom plane clearance differs from the registered gap'
        )
    path = [
        ends[0],
        point((*ends[0][:2], height)),
        point((*ends[1][:2], height)),
        ends[1],
    ]
    route = measure(model, path)
    if not route['clear']:
        raise ArithmeticError('The proposed interior polyline is obstructed')
    domain = model.domain
    assert isinstance(domain, Box)
    return dict(
        basins_xy_nm=[list(map(str, p[:2])) for p in ends],
        basin_height2_nm2=str((step * F(3, 4)) ** 2),
        plane_margin_nm=str(plane_margin),
        section_area_nm2=str(
            (domain.upper[1] - domain.lower[1]) * (domain.upper[2] - domain.lower[2])
        ),
        route=route,
    )


def reference() -> dict:
    """Check full-hull connectivity independently of the native region graph."""
    model, original, settings = fixture()
    result = geometry(model, original, settings)
    ends = result['route']['points_nm']
    checked = CheckedTopology(model, topology_certificate(model))
    row = checked.query_anchors(
        anchors={
            key: point(list(map(F, p)))
            for key, p in (('left', ends[0]), ('right', ends[-1]))
        },
        pairs=[('left', 'right')],
    )
    if not row['pairs'][0]['connected']:
        raise ArithmeticError('The independent checker lost the free interior passage')
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        certificate_sha256=row['topology_certificate_sha256'],
        inventory=[checked.result[k] for k in ('n_components', 'n_boundary_patches')],
        **result,
    )


def read_reference() -> dict:
    """Read the independently checked frozen reference."""
    return json.loads(
        gzip.decompress(base._read('interior_only_reference_v1.json.gz', REFERENCE))
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Locate the banks and check volume passage and wall separation separately."""
    model, original, settings = fixture()
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('Expected the captured strict graph')
    inventory = [len(data.dfn.region_graph[key]) for key in ('components', 'openings')]
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    areas = topo.get_feature_wall_areas(parent.feature_id)
    selected = banks(
        model,
        {
            i
            for i, area in areas['atoms'].items()
            if puw.get_value(area['wall']['interval'][0], to_unit='nm**2') > 0
        },
    )
    bound = [
        _bind_pass(model, data, areas, b['xy_nm'], b['limiting_atoms'])
        for b in selected
    ]
    ends = [puw.quantity(list(map(F, p['lift_nm'])), 'nm') for p in bound]
    passage = topo.get_point_passage(*ends, backend=backend)
    left, right = [set(b['limiting_atoms']) for b in selected]
    unit = F(original['lattice_unit_nm'])
    layers = [
        wall_separation(model, left, right, unit * F(t))
        for t in settings['wall_layer_samples_lattice_units']
    ]
    if (
        ref['model_sha256'] != model.digest
        or ref['protocol_sha256'] != PROTOCOL
        or inventory != ref['inventory']
        or [b['xy_nm'] for b in selected] != ref['basins_xy_nm']
        or {b['height2_nm2'] for b in selected} != {ref['basin_height2_nm2']}
        or passage['status'] != 'connected'
        or [r['status'] for r in layers] != ['separate', 'separate', 'unresolved']
    ):
        raise ArithmeticError(
            'The native join or the wall separation differs from the reference'
        )
    path = [point(list(map(F, p))) for p in ref['route']['points_nm']]
    cut = Sections(model).cut(point((0, 0, 0)), point((1, 0, 0)))
    (patch,) = cut.parts
    area = F(ref['section_area_nm2'])
    if not patch.area.lower <= area <= patch.area.upper:
        raise ArithmeticError('The complete middle section should be free')
    return dict(
        model_sha256=model.digest,
        inventory=inventory,
        basins=selected,
        wall_support=bound,
        wall_layers=layers,
        graph_route={k: passage[k] for k in ('status', 'route')},
        depth_tree=base._depth_support(data, passage),
        route=trace(model, data, path),
        section=dict(
            patches=len(cut.parts),
            area_nm2=[str(patch.area.lower), str(patch.area.upper)],
        ),
        source_attribution=data.attribution,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    record = (
        reference()
        if args.stage == 'reference'
        else observe(read_reference(), backend=args.backend)
    )
    _write(args.output, record)
