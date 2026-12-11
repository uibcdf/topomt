"""Resolve an orthogonal subdivision of a fixed open-probe DFN support."""

from collections import defaultdict
from dataclasses import replace
from fractions import Fraction
from itertools import pairwise, product

from devtools.benchlab.chamber_boundary_sections import _nearby
from devtools.benchlab.multiarm_chamber import _plane
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import contains
from topomt.dfnd._component_graph import _partition
from topomt.dfnd.core.probe_regions import ProbeAtlas


def _clipped(source: Model, box: Box) -> Model:
    # Balls disjoint from the closed clip cannot affect strict free space.
    return replace(
        source, domain=box, atoms=_nearby(source, box.vertices, source.probe)
    )


def _clip_points(checked: CheckedTopology, positions: dict) -> dict:
    rows = list(positions.items())
    locations = {}
    for i in range(0, len(rows), 32):
        result = checked.query_anchors(anchors=dict(rows[i : i + 32]), pairs=[])
        locations.update(result['locations'])
    return locations


def subdivide(
    source: Model, axes: list[list[Fraction]], anchors: dict[str, Point]
) -> dict:
    """Glue all strict free pieces of adjacent clips on their shared face."""
    if not isinstance(source.domain, Box):
        raise ValueError('The window partition requires a box hull')
    atlas = ProbeAtlas(
        [a.center for a in source.atoms], [a.radius for a in source.atoms], source.probe
    )
    data = native_data(source, backend='python')
    native = data.dfn.region_graph
    if native is None:
        raise ValueError('The partition must refine a strict DFN')
    original = {
        f'region:{r["id"]}': point(list(map(Fraction, r['witness_nm'])))
        for r in native['nodes']
    }
    sample_points = {**original, **anchors}
    assignments: dict[str, set[int]] = defaultdict(set)
    interfaces: dict = defaultdict(list)
    hull_faces: dict[int, set[tuple[int, int]]] = defaultdict(set)
    faces = {}
    nodes: list[dict] = []
    ranges = [list(pairwise(values)) for values in axes]
    clips = []
    for cell in product(*(range(len(bounds)) for bounds in ranges)):
        ends = [ranges[i][index] for i, index in enumerate(cell)]
        lower, upper = tuple(zip(*ends, strict=True))
        box = Box(point(lower), point(upper))
        model = _clipped(source, box)
        checked = CheckedTopology(model, topology_certificate(model))
        receipt = checked.result
        ids = {}
        for region in receipt['regions']:
            index = len(nodes)
            ids[region['region_id']] = index
            nodes.append(dict(cell=cell, native_region_ids=[]))
        if not ids:
            continue
        clips.append((cell, receipt['n_components']))
        positions = {name: p for name, p in sample_points.items() if contains(box, p)}
        tags = {}
        for axis, index in enumerate(cell):
            for sign in (-1, 1):
                boundary = index + (sign == 1)
                face = _plane(box, axis, axes[axis][boundary])
                if face not in faces:
                    supported = atlas.polygon(
                        [tuple(p * atlas.scale for p in q) for q in face]
                    )
                    faces[face] = [
                        point(list(map(Fraction, atlas.witnesses_nm(p))))
                        for p in supported.pieces
                    ]
                for j, p in enumerate(faces[face]):
                    name = f'face:{axis}:{sign}:{j}'
                    positions[name] = p
                    tags[name] = (face, j, axis, boundary, sign)
        for name, location in _clip_points(checked, positions).items():
            region = location['region_id']
            if region is None:
                if name in tags:
                    raise ArithmeticError(
                        'Shared-face witness did not fit both incident clips'
                    )
                continue
            node = ids[region]
            if name in tags:
                face, j, axis, boundary, sign = tags[name]
                if boundary in (0, len(axes[axis]) - 1):
                    hull_faces[node].add((axis, sign))
                else:
                    interfaces[face, j, axis, boundary].append(node)
            else:
                assignments[name].add(node)
                if name in original:
                    nodes[node]['native_region_ids'].append(int(name.split(':')[1]))
    edges = set()
    for (_, _, axis, boundary), members in interfaces.items():
        if len(members) != 2:
            raise ArithmeticError('An interior face witness needs two certified owners')
        a, b = sorted(members)
        edges.add((a, b, axis, boundary))
    adjacency = _adjacency(len(nodes), sorted(edges))
    groups = _partition(adjacency, adjacency)
    group_of = {v: i for i, g in enumerate(groups) for v in g}
    received = [
        {group_of[v] for i in c['region_ids'] for v in assignments[f'region:{i}']}
        for c in native['components']
    ]
    if (
        len(groups) != len(received)
        or {next(iter(g)) for g in received if len(g) == 1} != set(range(len(groups)))
        or any(not assignments[name] for name in sample_points)
    ):
        raise ArithmeticError(
            'The open refined support differs from the original DFN witnesses'
        )
    if any(len(assignments[name]) != 1 for name in anchors):
        raise ValueError(
            'Study center and mouth anchors must identify one refined region each'
        )
    return dict(
        result_key=data.dfn.parameters['result_key'],
        axes_nm=[[str(v) for v in values] for values in axes],
        nodes=nodes,
        edges=sorted(edges),
        hull_faces={node: sorted(tags) for node, tags in hull_faces.items()},
        anchors={name: next(iter(assignments[name])) for name in anchors},
        open_components=groups,
        positive_clips=clips,
    )


def _adjacency(size: int, edges: list) -> dict[int, set[int]]:
    adj: dict[int, set[int]] = {i: set() for i in range(size)}
    for a, b, *_ in edges:
        adj[a].add(b)
        adj[b].add(a)
    return adj


def _chamber_cut(
    graph: dict, bounds: list[tuple[int, int]], directions: dict[str, tuple[int, int]]
) -> dict:
    inside = {
        i
        for i, row in enumerate(graph['nodes'])
        if all(a <= j < b for j, (a, b) in zip(row['cell'], bounds, strict=True))
    }
    adj = _adjacency(len(graph['nodes']), graph['edges'])
    core = _partition(adj, inside)
    outside = _partition(adj, adj.keys() - inside)
    owner = {n: i for i, part in enumerate(outside) for n in part}
    names = {v: k for k, v in directions.items()}
    touching: dict[int, set] = defaultdict(set)
    for a, b, axis, _ in graph['edges']:
        if (a in inside) == (b in inside):
            continue
        inner, outer = (a, b) if a in inside else (b, a)
        sign = (
            1
            if graph['nodes'][outer]['cell'][axis] > graph['nodes'][inner]['cell'][axis]
            else -1
        )
        touching[owner[outer]].add((axis, sign))
    attachments = []
    valid = (
        len(core) == 1
        and graph['anchors']['center'] in inside
        and not any(graph['hull_faces'].get(node) for node in inside)
    )
    for index, shared in sorted(touching.items()):
        group = outside[index]
        exposed = {
            tuple(face) for n in group for face in graph['hull_faces'].get(n, [])
        }
        exits = {
            name for name in directions if graph['anchors'][f'{name}_mouth'] in group
        }
        sides = {names.get(tag) for tag in shared}
        valid = valid and len(exits) == 1 and sides == exits and exposed == shared
        attachments.append(
            dict(
                nodes=group,
                windows=sorted(name for name in sides if name is not None),
                mouths=sorted(exits),
            )
        )
    face_labels = [name for row in attachments for name in row['windows']]
    valid = valid and sorted(face_labels) == sorted(directions)
    return dict(valid=valid, interior=sorted(inside), attachments=attachments)
