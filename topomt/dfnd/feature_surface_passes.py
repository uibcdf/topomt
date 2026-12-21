"""Certify a continuous wall pass or layer separation on a registered wet parent."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import ceil

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import locate_anchor
from ._component_graph import _distances, _incidence, bottom_up
from ._wall_chart import _births, _closed_ball_groups, _predict_wall_passes, _wall_chart
from .core.region_volume import _root
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .identity import _digest
from .point_passage import _path
from .wall_areas import _measure


@dataclass(frozen=True)
class _WallFrame:
    axes: tuple[int, int]
    normal_axis: int
    sign: int
    origin: F
    height: F

    def project(self, p):
        i, j = self.axes
        return (p[i], p[j], self.sign * (p[self.normal_axis] - self.origin))

    def world(self, x, y, height):
        p = [F(0)] * 3
        p[self.axes[0]], p[self.axes[1]] = x, y
        p[self.normal_axis] = self.origin + self.sign * height
        return p


def _frame(atoms, selected):
    centers = {p for p, _ in atoms.values()}
    axes = list(zip(*centers, strict=True))
    extents = [(min(axis), max(axis)) for axis in axes]
    if any(lo == hi for lo, hi in extents) or not set(product(*extents)) <= centers:
        return None
    for normal, (lo, hi) in enumerate(extents):
        wall = {atoms[i][0][normal] for i in selected}
        if wall in ({lo}, {hi}):
            a, b = (i for i in range(3) if i != normal)
            if all(len({atoms[i][0][axis] for i in selected}) > 1 for axis in (a, b)):
                return _WallFrame(
                    (a, b), normal, 1 if wall == {lo} else -1, wall.pop(), hi - lo
                )
    return None


def _bounds(atoms, selected):
    axes = list(zip(*(atoms[i][0][:2] for i in sorted(selected)), strict=True))
    return tuple(map(min, axes)), tuple(map(max, axes))


def _ceiling(atoms, selected, probe, height, bounds):
    """Prove a band above the chart avoids all other balls inside the hull."""
    lo, hi = bounds
    ceiling = height
    for i, (p, r) in atoms.items():
        if i in selected or p[2] - r - probe >= ceiling:
            continue
        distance2 = sum(
            max(0, lower - x, x - upper) ** 2
            for x, lower, upper in zip(p[:2], lo, hi, strict=True)
        )
        if distance2 <= (r + probe) ** 2:
            ceiling = min(ceiling, p[2] - r - probe)
    upper = max(atoms[i][1] + probe for i in selected)
    return ceiling if ceiling > upper else None


def _separation(groups, basins, thickness):
    by_atom = {atom: i for i, group in enumerate(groups) for atom in group}
    a, b = ({by_atom[i] for i in basin['atom_indices']} for basin in basins)
    return dict(
        status='separate' if a.isdisjoint(b) else 'unresolved',
        thickness_nm=str(thickness),
        endpoint_groups=[sorted(a), sorted(b)],
        ball_groups=groups,
    )


def _wall_squared(atoms, probe, x, y):
    values = {
        i: (r + probe) ** 2 - (x - p[0]) ** 2 - (y - p[1]) ** 2
        for i, (p, r) in atoms.items()
    }
    maximum = max(values.values())
    return maximum, [i for i in sorted(values) if values[i] == maximum]


def _height_bounds(squared):
    lo, hi = _root(squared)
    return lo, lo if lo**2 == squared else hi


def _bind(data, parent, areas, frame, floor, ceiling, xy, height2, backend, atoms=None):
    x, y = map(F, xy)
    probe = F(data.dfn.query.probe_radius)
    squared, owners = _wall_squared(floor, probe, x, y)
    selected = owners if atoms is None else atoms
    if squared != F(height2) or not set(selected) <= set(owners):
        raise ArithmeticError(
            'The wall event does not match its exposed sphere support'
        )
    _, high = _height_bounds(squared)
    scale = 1 << 32
    lift = F(ceil(high * scale), scale) + F(1, 2048)
    if lift >= ceiling:
        lift = (ceiling + high) / 2
    if not high <= lift < ceiling:
        return None
    witness = frame.world(x, y, lift)
    hit = locate_anchor(data, puw.quantity(witness, 'nm'), backend=backend)
    if hit['component_id'] != parent['id'] or hit['fit'] != 'free':
        return None
    supported = {i: [] for i in selected}
    for rid in hit['region_ids']:
        for i in supported:
            row = areas['regions'][rid]['atoms'].get(i)
            if row and puw.get_value(row['wall']['interval'][0], to_unit='nm**2') > 0:
                supported[i].append(rid)
    if not all(supported.values()):
        return None
    return dict(
        xy_nm=list(xy),
        lift_nm=list(map(str, witness)),
        region_ids=hit['region_ids'],
        regions_by_atom=supported,
    )


def _basin_binding(data, parent, areas, frame, floor, ceiling, basin, backend):
    bound = [
        _bind(
            data,
            parent,
            areas,
            frame,
            floor,
            ceiling,
            xy,
            basin['height2_nm2'],
            backend,
        )
        for xy in basin['vertices_xy_nm']
    ]
    if any(row is None for row in bound):
        return None
    return dict(
        basin,
        witnesses=bound,
        atom_indices=sorted({i for row in bound for i in row['regions_by_atom']}),
    )


def _interior(adjacency, edges, boundary, basins):
    a, b = [
        {i for row in basin['witnesses'] for i in row['region_ids']} for basin in basins
    ]
    neighbors = {i: {} for i in adjacency}
    for (i, j), edge in edges.items():
        neighbors[i][j] = neighbors[j][i] = edge
    route = _path(neighbors, _distances(neighbors, a), b)
    if route is None:
        raise ArithmeticError(
            'The wall basins do not share the captured finite wet component'
        )
    depth_join = None
    if boundary:
        tree = bottom_up(adjacency, set().union(*boundary.values()))
        depth = tree['depths']
        level, group = next(
            (level, group)
            for level in tree['levels']
            for group in level['groups']
            if a.intersection(group['region_ids'])
            and b.intersection(group['region_ids'])
        )
        depth_join = dict(
            depth_hops=level['depth'],
            endpoint_depths_hops=[sorted({depth[i] for i in end}) for end in (a, b)],
            region_ids=group['region_ids'],
        )
    return dict(status='connected', route=route, depth_join=depth_join)


def _chart_geometry(atoms, selected, probe, frame):
    bounds = _bounds(atoms, selected)
    if any(a == b for a, b in zip(*bounds, strict=True)):
        return None
    ceiling = _ceiling(atoms, selected, probe, frame.height, bounds)
    if ceiling is None:
        return None
    floor = {i: atoms[i] for i in sorted(selected)}
    return floor, ceiling, bounds


def _wall_predictions(atoms, selected, probe, frame, groups):
    floor_groups = [
        set(group) & selected for group in groups if selected.intersection(group)
    ]
    if len(floor_groups) not in (1, 2):
        return None
    charts = [_chart_geometry(atoms, group, probe, frame) for group in floor_groups]
    if any(chart is None for chart in charts):
        return None
    basins = []
    if len(charts) == 1:
        floor, ceiling, bounds = charts[0]
        prediction = _predict_wall_passes(*_wall_chart(floor, probe, bounds))
        for basin in prediction['selected_basins']:
            basins.append((basin, floor, ceiling))
        return prediction, basins
    for floor, ceiling, bounds in charts:
        atlas, heights, edges = _wall_chart(floor, probe, bounds)
        births = _births(heights, edges)
        height, points = births[0]
        if len(births) > 1 and height == births[1][0]:
            raise ValueError('A wall bank has several equally low basins')
        xy = [[str(F(v, atlas.scale)) for v in p[:2]] for p in points]
        basins.append(
            (dict(height2_nm2=str(height), vertices_xy_nm=xy), floor, ceiling)
        )
    basins.sort(key=lambda row: tuple(map(F, row[0]['vertices_xy_nm'][0])))
    return None, basins


@attributed('component_analysis')
def _feature_surface_passes(topo, feature, wall_atom_indices, thickness, backend):
    data = getattr(topo, 'dfnd', None)
    graph, key = _checked_graph(data)
    _, parent = _parent(data, feature)
    network = data.network
    atoms = {
        int(i): (tuple(map(F, p)), F(r))
        for i, p, r in zip(
            network.atom_indices_map,
            network.atom_coords,
            network.atom_radii,
            strict=True,
        )
    }
    wall = set(wall_atom_indices)
    if not wall <= atoms.keys():
        raise ValueError('The designated wall contains unknown source atom indices')
    adjacency, edges, boundary = _incidence(graph, parent)
    probe = F(data.dfn.query.probe_radius)
    out = dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=parent['id'],
        component_key=parent['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        probe_radius_nm=float(probe),
        method='coplanar_wall_height',
        wall_atom_indices=sorted(wall),
        frame=None,
        basins=[],
        passes=[],
        openings=_openings(topo, feature, graph, parent, boundary),
        interior=None,
        layer_separation=None,
        first_join_height2_nm2=None,
        first_join_height_interval_nm=None,
        source_attribution=data.attribution,
    )
    frame = _frame(atoms, wall)
    if frame is None:
        return dict(out, status='unresolved', reason='unsupported_wall_plane')
    out['frame'] = dict(
        chart_axes=list(frame.axes),
        normal_axis=frame.normal_axis,
        normal_sign=frame.sign,
        plane_coordinate_nm=str(frame.origin),
    )
    local = {i: (frame.project(p), r) for i, (p, r) in atoms.items()}
    zero = _closed_ball_groups(local, probe)
    try:
        proposed = _wall_predictions(local, wall, probe, frame, zero)
    except ValueError as exc:
        return dict(out, status='unresolved', reason=str(exc))
    if proposed is None:
        return dict(out, status='unresolved', reason='unsupported_wall_chart')
    prediction, endpoints = proposed
    areas, _, _ = _measure(data, feature)
    basins = [
        _basin_binding(data, parent, areas, frame, floor, ceiling, basin, backend)
        for basin, floor, ceiling in endpoints
    ]
    if any(b is None for b in basins):
        return dict(out, status='unresolved', reason='missing_basin_wall_support')
    out['basins'] = basins
    out['interior'] = _interior(adjacency, edges, boundary, basins)
    groups = _closed_ball_groups(local, probe + thickness) if thickness else zero
    separation = out['layer_separation'] = _separation(groups, basins, thickness)
    if prediction is None:
        disconnected = separation['status'] == 'separate'
        return dict(
            out,
            status='separate' if disconnected else 'unresolved',
            reason=None if disconnected else 'wall_layer_overlap',
        )

    height2 = prediction['first_join_height2_nm2']
    _, floor, ceiling = endpoints[0]
    witnesses = [
        _bind(
            data,
            parent,
            areas,
            frame,
            floor,
            ceiling,
            p['xy_nm'],
            height2,
            backend,
            p['limiting_atoms'],
        )
        for p in prediction['passes']
    ]
    if not witnesses or any(w is None for w in witnesses):
        return dict(out, status='unresolved', reason='missing_pass_wall_support')
    if separation['status'] == 'separate':
        raise ArithmeticError(
            'A certified wall chart contradicts the wall-layer separation'
        )
    return dict(
        out,
        status='connected',
        reason=None,
        first_join_height2_nm2=height2,
        first_join_height_interval_nm=tuple(map(str, _height_bounds(F(height2)))),
        passes=[
            dict(p, witness=w)
            for p, w in zip(prediction['passes'], witnesses, strict=True)
        ],
    )
