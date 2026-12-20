"""Locate the first join of two basins on a designated spherical wall chart."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from typing import Literal

from devtools.benchlab import surface_pass as base
from devtools.benchlab.aperture import Sections
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.shape_study import locate
from devtools.benchlab.side_arm_study import simple_transit
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.edge_volume import _closest
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed, scientific_call
from topomt.dfnd._component_graph import _partition
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core._homogeneous import planar_skeletons
from topomt.dfnd.core.mesh_seams import _area
from topomt.dfnd.core.probe_regions import ProbeAtlas, _cap, cross, sub
from topomt.dfnd.data import DFNDData

INPUT = 'c696ad0616a4b2b722c4fa22accab45bb97dbba1b3b7e9f5bd235fa983e29952'
PROTOCOL = '44afd1c7d47682276b28863af25b0c762da9f0716ab0b2dc47fb8b5236c48f5b'
REFERENCE = '09996f3156059ed2b42a707f6182dc8048cff55cd65ad5f29e808686d3a479d2'
CASES = ('symmetric', 'asymmetric')
VERTICAL = (0, 0, 1)
Point = tuple[F, ...]
Edge = tuple[Point, Point]


def fixture(case: str) -> tuple[Model, dict, dict]:
    """Apply the frozen wall-row intervention in the original frame."""
    model, original = base.fixture()
    variant = json.loads(base._read('asymmetric_input_v1.json', INPUT))
    base._read('wall_sweep_protocol.md', PROTOCOL)
    if variant['base_input_sha256'] != model.source_sha256 or case not in CASES:
        raise ValueError('The wall variant needs the original floor and frame')
    assert isinstance(model.domain, Box)
    if case == 'asymmetric':
        unit = F(original['lattice_unit_nm'])
        shift = variant['moved_floor_and_roof_row']
        old, new = unit * F(shift['from_y']), unit * F(shift['to_y'])
        atoms = tuple(
            replace(a, center=point((a.center[0], new, a.center[2])))
            if a.center[1] == old
            else a
            for a in model.atoms
        )
        x, _, z = model.domain.upper
        hull = Box(model.domain.lower, point((x, new, z)))
        if not set(hull.vertices) <= {a.center for a in atoms}:
            raise ArithmeticError('The moved roof and floor must still define the hull')
        model = replace(model, atoms=atoms, domain=hull, source_sha256=INPUT)
    return model, original, variant


def _chart(model: Model, atoms: list[Atom]):
    floor = sorted(
        (a for a in model.atoms if a.center[2] == 0), key=lambda a: a.source_id
    )
    if (
        not isinstance(model.domain, Box)
        or sorted(atoms, key=lambda a: a.source_id) != floor
    ):
        raise ValueError('The chart needs all floor atoms of a rectangular hull')
    upper_wall = max(a.radius + model.probe for a in floor)
    if any(
        a.center[2] - a.radius - model.probe <= upper_wall
        for a in model.atoms
        if a.center[2]
    ):
        raise ValueError('An upper ball intersects the possible floor heights')
    atlas = ProbeAtlas(
        [a.center for a in floor], [a.radius for a in floor], model.probe
    )
    if len(atlas.sites) != len(floor):
        raise ValueError('Duplicate wall centers')
    lo, hi = model.domain.lower, model.domain.upper
    bounds = tuple(
        point((x * atlas.scale, y * atlas.scale, 0))
        for x, y in ((lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1]), (lo[0], hi[1]))
    )
    planes = [
        [atlas.bisector(i, j) for j in atlas.sites if j != i] for i in atlas.sites
    ]
    edges: dict[Edge, set[int]] = defaultdict(set)
    vertices: set[Point] = set()
    covered = F(0)
    for i, (points, sides) in enumerate(planar_skeletons(bounds, planes)):
        face = _cap(points, VERTICAL)
        area = _area(face, (0, 1))
        if not area:
            continue
        covered += area
        vertices.update(points)
        for edge in sides:
            edges[edge].add(i)
    if covered != _area(bounds, (0, 1)):
        raise ArithmeticError('The clipped power cells do not cover the footprint')
    # Split both copies of shared collinear edges at every incident vertex.
    common: dict[Edge, set[int]] = defaultdict(set)
    for (a, b), owners in edges.items():
        points = sorted(
            p for p in vertices if a <= p <= b and not any(cross(sub(p, a), sub(b, a)))
        )
        for edge in pairwise(points):
            common[edge].update(owners)
    scale2 = atlas.scale**2
    heights = {
        p: F(-min(atlas.power(p, i) for i in atlas.sites), scale2)
        for p in sorted(vertices)
    }
    if min(heights.values()) <= 0:
        raise ValueError('The floor must define positive height throughout the chart')
    saddles = {}
    for edge, owners in sorted(common.items()):
        owner = min(owners)
        peak = _closest(atlas.xyz[owner], *edge)
        height = F(-atlas.power(peak, owner), scale2)
        if height < max(heights[p] for p in edge) or height != F(
            -min(atlas.power(peak, i) for i in atlas.sites), scale2
        ):
            raise ArithmeticError('An edge peak is outside its stated wall carrier')
        saddles[edge] = height, peak, [floor[i].source_id for i in sorted(owners)]
    return atlas, heights, saddles


def _births(heights, saddles):
    """Record plateaus that have no incident lower-height component."""
    by_level = defaultdict(set)
    immediate = {p: set() for p in heights}
    for p, height in heights.items():
        by_level[height].add(p)
    for (a, b), (threshold, _, _) in saddles.items():
        for p, q in ((a, b), (b, a)):
            if heights[p] == threshold:
                immediate[p].add(q)
    return [
        (level, group)
        for level, tied in sorted(by_level.items())
        for group in _partition(immediate, tied)
        if not any(heights[q] < level for p in group for q in immediate[p])
    ]


def _trigger_edges(heights, saddles, selected):
    """Contract older components and retain every simple joining route at the event."""
    by_level = defaultdict(list)
    for edge, (threshold, _, _) in saddles.items():
        by_level[threshold].append(edge)
    links = {p: set() for p in heights}
    start, end = selected
    start_level = max(heights[start], heights[end])
    for level, added in sorted(by_level.items()):
        active = (
            [p for p in heights if heights[p] <= level] if level >= start_level else ()
        )
        before = _partition(links, active)
        for a, b in added:
            links[a].add(b)
            links[b].add(a)
        if not active:
            continue
        after = _partition(links, active)
        if not any(start in group and end in group for group in after):
            continue
        # Give every new crossing a node. This keeps parallel tied crossings
        # distinct when the already connected basins collapse to single nodes.
        event_links: dict[int, set[int]] = defaultdict(set)
        owner = {p: i for i, group in enumerate(before) for p in group}
        crossings = {}
        for edge in added:
            a, b = [owner[p] for p in edge]
            if a == b:
                continue
            i = len(before) + len(crossings)
            crossings[i] = edge
            event_links[i].update((a, b))
            event_links[a].add(i)
            event_links[b].add(i)
        routes = scientific_call(
            'networkx',
            simple_transit,
            event_links,
            {0: {owner[start]}, 1: {owner[end]}},
        )
        return level, [crossings[i] for i in sorted(routes & crossings.keys())]
    raise ArithmeticError('The two wall basins never meet within the supplied chart')


@attributed('geometry', route='benchlab', retain=False)
def detect(model: Model, atoms: list[Atom]) -> dict:
    """Find the two lowest births and report the crossings at their first join."""
    atlas, heights, saddles = _chart(model, atoms)
    births = _births(heights, saddles)
    if len(births) < 2 or len(births) > 2 and births[1][0] == births[2][0]:
        raise ValueError('The chart does not define two unambiguous lowest basins')
    chosen = sorted(births[:2], key=lambda b: b[1])
    level, edges = _trigger_edges(heights, saddles, [group[0] for _, group in chosen])

    def xy(p):
        return [str(F(v) / atlas.scale) for v in p[:2]]

    def basin(row):
        height, group = row
        return dict(height2_nm2=str(height), vertices_xy_nm=[xy(p) for p in group])

    passes: dict[Point, dict] = {}
    for edge in edges:
        _, p, atoms_on_edge = saddles[edge]
        row = passes.setdefault(
            p, dict(xy_nm=xy(p), limiting_atoms=[], support_edges=[])
        )
        row['limiting_atoms'] = sorted(set(row['limiting_atoms']).union(atoms_on_edge))
        row['support_edges'].append([xy(v) for v in edge])
    return dict(
        selected_basins=list(map(basin, chosen)),
        births=list(map(basin, births)),
        first_join_height2_nm2=str(level),
        passes=[passes[p] for p in sorted(passes)],
        graph_vertices=len(heights),
        graph_edges=len(saddles),
    )


def oracle(case: str) -> dict:
    """Evaluate the row-spacing formulas independently of the chart graph."""
    _, original, variant = fixture(case)
    unit = F(original['lattice_unit_nm'])
    north = (
        F(1) if case == 'symmetric' else F(variant['moved_floor_and_roof_row']['to_y'])
    )
    y = (north * north - 1) / (2 * north)
    expanded = F(original['floor_radius_lattice_units']) + F(
        original['probe_lattice_units']
    )
    return dict(
        basins_xy_nm=[[str(sign * unit), str(y * unit)] for sign in (-1, 1)],
        basin_height2_nm2=str((expanded**2 - 1 - y * y) * unit**2),
        first_join_height2_nm2=str((expanded**2 - (north / 2) ** 2) * unit**2),
        first_passes_xy_nm=[
            ['0', str(c * unit)]
            for c in ([-F(1, 2), F(1, 2)] if north == 1 else [north / 2])
        ],
        later_pass_height2_nm2=None
        if north == 1
        else str((expanded**2 - F(1, 4)) * unit**2),
        patch_counts=[0, 0 if north == 1 else 1, 2],
    )


def _caps(model, original, variant):
    domain = model.domain
    for cutoff in variant['test_caps_lattice_units']:
        cap = F(cutoff) * F(original['lattice_unit_nm'])
        yield (
            cap,
            replace(model, domain=Box(domain.lower, point((*domain.upper[:2], cap)))),
        )


def reference(case: str) -> dict:
    """Check full and capped 3D connectivity independently of the wall graph."""
    model, original, variant = fixture(case)
    assert isinstance(model.domain, Box)
    result = oracle(case)
    unit = F(original['lattice_unit_nm'])
    anchors = {
        k: base._lifted(F(x) / unit, F(y) / unit, model, unit, original)[0]
        for k, (x, y) in zip(('left', 'right'), result['basins_xy_nm'], strict=True)
    }
    receipts = []
    join = F(result['first_join_height2_nm2'])
    for cap, clipped in [
        *_caps(model, original, variant),
        (model.domain.upper[2], model),
    ]:
        checked = CheckedTopology(clipped, topology_certificate(clipped))
        row = checked.query_anchors(anchors=anchors, pairs=[('left', 'right')])
        connects = row['pairs'][0]['connected']
        if connects != (cap**2 > join):
            raise ArithmeticError(
                'Independent cap membership disagrees with the analytic barrier'
            )
        receipts.append(
            dict(
                cap_nm=str(cap),
                connects=connects,
                components=checked.result['n_components'],
                openings=checked.result['n_boundary_patches'],
                certificate_sha256=row['topology_certificate_sha256'],
            )
        )
    return dict(
        model_sha256=model.digest, protocol_sha256=PROTOCOL, receipts=receipts, **result
    )


def read_reference() -> dict:
    """Receive the cap reference frozen before the independent DFND experiment."""
    return json.loads(
        gzip.decompress(base._read('wall_sweep_reference_v1.json.gz', REFERENCE))
    )


def _bind_pass(model, data, areas, xy, atoms):
    x, y = map(F, xy)
    h2, owners = base._floor_squared(model, x, y)
    if not set(atoms) <= set(owners):
        raise ArithmeticError(
            'A predicted limiting atom does not support the wall at the pass'
        )
    p = point((x, y, base._above_square_root(h2) + F(1, 2048)))
    location = locate(data, p)
    support: dict[int, list[int]] = {i: [] for i in atoms}
    for rid in location['region_ids']:
        for i in support:
            atom = areas['regions'][rid]['atoms'].get(i)
            if atom and puw.get_value(atom['wall']['interval'][0], to_unit='nm**2') > 0:
                support[i].append(rid)
    if not all(support.values()):
        raise ArithmeticError('A predicted pass atom has no native wall support')
    return dict(xy_nm=xy, lift_nm=list(map(str, p)), regions_by_atom=support)


def observe(case: str, ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Predict on native wall supports before consulting the physical cap reference."""
    model, original, variant = fixture(case)
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('The wall sweep needs a captured strict DFN')
    graph = data.dfn.region_graph
    inventory = [len(graph[k]) for k in ('components', 'openings')]
    (parent,) = [f for f in topo.values() if f.feature_type != 'mouth']
    areas = topo.get_feature_wall_areas(parent.feature_id)
    atoms = [
        a for a in model.atoms if a.center[2] == 0 and a.source_id in areas['atoms']
    ]
    predicted = detect(model, atoms)
    if (
        ref['model_sha256'] != model.digest
        or ref['protocol_sha256'] != PROTOCOL
        or inventory != [ref['receipts'][-1][key] for key in ('components', 'openings')]
        or predicted['first_join_height2_nm2'] != ref['first_join_height2_nm2']
        or [row['xy_nm'] for row in predicted['passes']] != ref['first_passes_xy_nm']
        or [row['vertices_xy_nm'] for row in predicted['selected_basins']]
        != [[p] for p in ref['basins_xy_nm']]
        or {row['height2_nm2'] for row in predicted['selected_basins']}
        != {ref['basin_height2_nm2']}
    ):
        raise ArithmeticError(
            'The automatic wall prediction differs from the independent reference'
        )
    sections = []
    for (cap, clipped), count in zip(
        _caps(model, original, variant), ref['patch_counts'], strict=True
    ):
        cut = Sections(clipped).cut(point((0, 0, 0)), point((1, 0, 0)))
        if len(cut.parts) != count:
            raise ArithmeticError(
                'The capped middle section differs from the wall-line oracle'
            )
        sections.append(
            dict(
                cap_nm=str(cap),
                patches=count,
                area_nm2=[[str(p.area.lower), str(p.area.upper)] for p in cut.parts],
            )
        )
    return dict(
        finite_inventory=inventory,
        prediction=predicted,
        sections=sections,
        pass_support=[
            _bind_pass(model, data, areas, row['xy_nm'], row['limiting_atoms'])
            for row in predicted['passes']
        ],
        basin_support=[
            _bind_pass(model, data, areas, p, base._floor_squared(model, *map(F, p))[1])
            for p in ref['basins_xy_nm']
        ],
        model_sha256=model.digest,
        source_attribution=data.attribution,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    if args.stage == 'reference':
        _write(args.output, {name: reference(name) for name in CASES})
    else:
        _write(
            args.output,
            {
                name: observe(name, ref, backend=args.backend)
                for name, ref in read_reference().items()
            },
        )
