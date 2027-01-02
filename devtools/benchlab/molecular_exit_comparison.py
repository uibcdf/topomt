"""Certify selected 2PK4 OpenCASTp mouth witnesses against physical exits."""

import argparse
import gzip
import json
from collections import defaultdict, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.folded_course_transfer import triangle_distance2
from devtools.benchlab.lysozyme_escape import certify_exit
from devtools.benchlab.probe_roadmap import ProbeRoadmap, crosses_triangle
from devtools.benchlab.provider_molecular_panel import (
    DATA,
    _archive_pdb,
    _shared_carriers,
)
from devtools.benchlab.static_molecular_panel import (
    MOLECULAR,
    _capture,
    _opencastp_identity,
    _parents,
    _xyz,
    arrays_digest,
    clearance,
)
from devtools.reference_validator.center_hull import _normal
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.polytope import _dot, _integer_coordinates
from devtools.reference_validator.verify.power_cells import _edge_clear
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.region_graph import _probe_atlas

CASE = '2pk4'
SCHEMA = 'topomt.benchlab.molecular-exits/1'
ROOT = MOLECULAR / CASE
RECEIPT = ROOT / 'exit_comparison_v1.json.gz'


def _mouth_inventory(result, discrepancies, model, topo, roadmap, backend):
    data = topo.dfnd
    net, graph = data.network, data.dfn.region_graph
    atlas = _probe_atlas(net, model.probe, backend)
    lookup = _AnchorLookup(data, graph, atlas)
    local_ids = {int(atom): index for index, atom in enumerate(net.atom_indices_map)}
    centers = {atom.source_id: atom.center for atom in model.atoms}
    owners = {parent['component_id']: parent['feature_id'] for parent in _parents(topo)}
    rows = []
    charts = {}
    for feature in result.features:
        fid = feature['source_id']
        if fid not in discrepancies:
            continue
        for mouth in feature['mouths']:
            records = []
            candidates = []
            for face in sorted(
                tuple(sorted(map(int, ids)))
                for ids in result.mouth_atom_triplets(fid, mouth['id'])
            ):
                triangle = tuple(centers[index] for index in face)
                charts[face] = triangle
                normal = _normal(*triangle)
                offset = _dot(normal, triangle[0])
                sides = [_dot(normal, a.center) - offset for a in model.atoms]
                if not any(normal):
                    raise ArithmeticError('A reported mouth triangle is degenerate')
                location = 'interior' if min(sides) < 0 < max(sides) else 'hull'
                samples = []
                local_face = tuple(sorted(local_ids[index] for index in face))
                centroid = point(
                    [sum(axis) / 3 for axis in zip(*triangle, strict=True)]
                )
                for piece in atlas.support(local_face).pieces:
                    raw_position = _xyz(atlas.witnesses_nm(piece))
                    position = raw_position
                    if triangle_distance2(position, *triangle):
                        raise ArithmeticError('The candidate does not lie on the chart')
                    bound = clearance(model, [position])
                    if bound['fit'] != 'free':
                        continue
                    if location == 'interior' and not roadmap.inside(position):
                        # A chart in the open hull can have an edge on the hull.
                        # Move its free witness toward the chart's centroid.
                        for denominator in (8, 32, 128, 512, 2048):
                            moved = point(
                                [
                                    p + (c - p) / denominator
                                    for p, c in zip(position, centroid, strict=True)
                                ]
                            )
                            limit = clearance(model, [moved])
                            if limit['fit'] == 'free' and roadmap.inside(moved):
                                position, bound = moved, limit
                                break
                    interior = roadmap.inside(position)
                    hit = lookup.locate(position)
                    samples.append(
                        dict(
                            position_nm=list(map(str, position)),
                            original_position_nm=list(map(str, raw_position)),
                            limit_A=bound['limit_A'],
                            dfnd_owner=owners.get(hit['component_id']),
                            certified_interior=interior,
                        )
                    )
                    if interior:
                        candidates.append((bound['limit_A'][0], face, position))
                records.append(dict(atoms=face, location=location, samples=samples))
            selected = max(candidates, default=None)
            rows.append(
                dict(
                    feature_id=fid,
                    mouth_id=mouth['id'],
                    triangles=records,
                    selected=None
                    if selected is None
                    else dict(
                        atoms=selected[1], position_nm=list(map(str, selected[2]))
                    ),
                )
            )
    return rows, charts


def _inside_endpoint(model, roadmap, exit_point):
    # Preserve a strict clearance by approaching the proposed patch from
    # the interior of the convex hull of all atom centers.
    for denominator in (32, 128, 512, 2048, 8192, 32768):
        position = point(
            [p + (c - p) / denominator for p, c in zip(exit_point, roadmap.centroid)]
        )
        if (
            roadmap.inside(position)
            and clearance(model, [position, exit_point])['fit'] == 'free'
        ):
            return position
    return None


def _route_to_exit(model, roadmaps, start, inside, endpoint, face, *, avoid=()):
    if inside is None or any(
        crosses_triangle(inside, endpoint, triangle) for triangle in avoid
    ):
        return None
    for roadmap in roadmaps:
        route = roadmap.path(start, inside, avoid=avoid)
        if route:
            return dict(
                grid_spacing_A=float(10 * roadmap.spacing),
                **certify_exit(model, [*route, endpoint], face),
            )
    return None


def _face_path(start, end, vertices, clear):
    """Find a sequence of verified straight segments on one convex triangle."""
    if start == end:
        return [start] if clear(start, end) else None
    previous = {}
    seen = {start}
    pending = deque([start])
    candidates = (end, *vertices)
    while pending:
        current = pending.popleft()
        for vertex in candidates:
            if vertex in seen or not clear(current, vertex):
                continue
            previous[vertex] = current
            seen.add(vertex)
            if vertex == end:
                path = [end]
                while path[-1] != start:
                    path.append(previous[path[-1]])
                return list(reversed(path))
            pending.append(vertex)
    return None


def _surface_links(model, topo, graph, opening_id, backend):
    """Certify connections along the hull between the exported patch witnesses."""
    centers = {atom.source_id: atom.center for atom in model.atoms}
    balls = [
        _integer_coordinates((*atom.center, atom.radius + model.probe))
        for atom in model.atoms
    ]
    groups = {
        pid: opening['id']
        for opening in graph['openings']
        for pid in opening['patch_ids']
    }
    net = topo.dfnd.network
    atlas = _probe_atlas(net, model.probe, backend)
    local_ids = {int(atom): i for i, atom in enumerate(net.atom_indices_map)}
    face_vertices = {}
    checked_segments = {}

    def candidates(face, triangle):
        if face not in face_vertices:
            ids = tuple(sorted(local_ids[i] for i in face))
            points = {_xyz(atlas.witnesses_nm(p)) for p in atlas.support(ids).labels}
            face_vertices[face] = sorted(
                p for p in points if triangle_distance2(p, *triangle) == 0
            )
        return face_vertices[face]

    def clear(start, end):
        key = tuple(sorted((start, end)))
        if key not in checked_segments:
            checked_segments[key] = _edge_clear(
                _integer_coordinates(start), _integer_coordinates(end), balls
            )
        return checked_segments[key]

    witnesses = {}
    witness_records = []
    hull_edges = defaultdict(list)
    checked_faces = set()
    for pid in sorted(groups):
        patch = graph['patches'][pid]
        face = tuple(sorted(patch['atom_indices']))
        triangle = tuple(centers[index] for index in face)
        if face not in checked_faces:
            normal = _normal(*triangle)
            d = _dot(normal, triangle[0])
            sides = [_dot(normal, atom.center) - d for atom in model.atoms]
            if not any(normal) or min(sides) < 0 < max(sides):
                raise ArithmeticError('A DFND opening does not use a supporting face')
            checked_faces.add(face)
        witness = _xyz(patch['witness_nm'])
        if triangle_distance2(witness, *triangle):
            raise ArithmeticError('A DFND opening witness is off its source face')
        witnesses[pid] = witness
        witness_records.append(
            dict(
                patch_id=pid,
                opening_id=groups[pid],
                atoms=face,
                position_nm=list(map(str, witness)),
            )
        )
        for edge in combinations(face, 2):
            hull_edges[edge].append((pid, face))

    fractions = [F(j, d) for d in (2, 4, 8, 16, 32) for j in range(1, d, 2)]
    links = []
    adjacent = defaultdict(set)
    for edge, parts in sorted(hull_edges.items()):
        if len({face for _, face in parts}) < 2:
            continue
        first, second = (centers[i] for i in edge)
        axis = next(i for i, (a, b) in enumerate(zip(first, second)) if a != b)
        ids = tuple(sorted(local_ids[i] for i in edge))
        proposals = [_xyz(atlas.witnesses_nm(p)) for p in atlas.support(ids).pieces]
        proposals.extend(
            point([x + t * (y - x) for x, y in zip(first, second, strict=True)])
            for t in fractions
        )
        positions = []
        for position in dict.fromkeys(proposals):
            t = (position[axis] - first[axis]) / (second[axis] - first[axis])
            if (
                0 <= t <= 1
                and position
                == point([x + t * (y - x) for x, y in zip(first, second, strict=True)])
                and clear(position, position)
            ):
                positions.append(position)
        for (a, fa), (b, fb) in combinations(parts, 2):
            if fa == fb:
                continue
            for position in positions:
                left = _face_path(
                    witnesses[a],
                    position,
                    candidates(fa, tuple(centers[i] for i in fa)),
                    clear,
                )
                if left is None:
                    continue
                right = _face_path(
                    position,
                    witnesses[b],
                    candidates(fb, tuple(centers[i] for i in fb)),
                    clear,
                )
                if right is not None:
                    adjacent[a].add(b)
                    adjacent[b].add(a)
                    links.append(
                        dict(
                            patch_ids=[a, b],
                            source_edge=edge,
                            position_nm=list(map(str, position)),
                            paths_nm=[
                                [list(map(str, p)) for p in path]
                                for path in (left, right)
                            ],
                            opening_ids=[groups[a], groups[b]],
                        )
                    )
                    break

    remaining = {pid for pid, owner in groups.items() if owner == opening_id}
    components = []
    while remaining:
        stack = [min(remaining)]
        connected = []
        while stack:
            current = stack.pop()
            if current in remaining:
                remaining.remove(current)
                connected.append(current)
                stack.extend(sorted(adjacent[current] & remaining, reverse=True))
        components.append(sorted(connected))
    return dict(
        samples_on_supporting_faces=witness_records,
        certified_links=links,
        common_opening_connected_sets=components,
        links_between_recorded_openings=[
            link for link in links if len(set(link['opening_ids'])) > 1
        ],
    )


def run(backend, *, challenge=True):
    from opencastp import analyze  # type: ignore[import-untyped]

    original = _opencastp_identity()
    earlier = json.loads((ROOT / 'provider_panel_v1.json').read_text())
    payload = _archive_pdb(DATA / 'CASTpFold_server' / f'{CASE}.zip')
    digest = sha256(payload).hexdigest()
    if earlier['pdb_sha256'] != digest:
        raise ValueError('The archived 2PK4 source changed')
    with TemporaryDirectory(prefix='topomt-2pk4-exits-') as folder:
        pdb = Path(folder) / f'{CASE}.pdb'
        pdb.write_bytes(payload)
        topo = _capture(pdb, 'all', backend)
    net, graph = topo.dfnd.network, topo.dfnd.dfn.region_graph
    matched = arrays_digest(net)
    if matched != earlier['input_arrays_sha256']:
        raise ValueError('The ordered 2PK4 centers, radii or atom indices changed')
    model = _received_model(topo.dfnd, digest)
    parents = _parents(topo)
    result = analyze(
        net.atom_coords,
        net.atom_radii,
        atom_indices=net.atom_indices_map,
        length_unit='nm',
        probe_radius=float(model.probe),
        pocket_definition='literature',
        backend='python',
        workers=1,
    )
    rows, _ = _shared_carriers(result.features, result.geometry, graph, parents)
    discrepancy = [
        row
        for row in rows
        if any(x['dfnd_openings'] != row['reported_mouths'] for x in row['matches'])
    ]
    # One shared DFND opening was recorded for the three discrepant rows.
    (parent_id,) = {m['feature_id'] for r in discrepancy for m in r['matches']}
    parent = next(r for r in parents if r['feature_id'] == parent_id)
    (opening_id,) = parent['opening_ids']
    (prior,) = [
        row for row in earlier['certificates'] if row['comparison'] == 'different_count'
    ]
    anchor = _xyz(prior['position']['position_nm'])
    (exit_trial,) = prior['hull_openings']
    ray = exit_trial['outward_ray']
    endpoint = _xyz(ray['points_nm'][-1])
    face = ray['source_triangle']
    roadmaps = [ProbeRoadmap(model, spacing) for spacing in (F(1, 20), F(1, 25))]
    inside = _inside_endpoint(model, roadmaps[0], endpoint)
    mouths, charts = _mouth_inventory(
        result, {r['source_id'] for r in discrepancy}, model, topo, roadmaps[0], backend
    )
    for row in mouths:
        if row['selected'] is not None:
            position = _xyz(row['selected']['position_nm'])
            row['common_exit_route'] = _route_to_exit(
                model, roadmaps, position, inside, endpoint, face
            )

    primary = _route_to_exit(model, roadmaps, anchor, inside, endpoint, face)
    crossed = []
    if primary is not None:
        path = list(map(_xyz, primary['points_nm']))
        crossed = [
            triangle_ids
            for triangle_ids, triangle in sorted(charts.items())
            if any(crosses_triangle(a, b, triangle) for a, b in pairwise(path))
        ]
    selected_charts = {
        triangle['atoms']
        for row in mouths
        if row['feature_id'] == prior['source_id']
        for triangle in row['triangles']
    }
    branch_bypass = _route_to_exit(
        model,
        roadmaps,
        anchor,
        inside,
        endpoint,
        face,
        avoid=tuple(charts[ids] for ids in sorted(selected_charts)),
    )
    bypass = _route_to_exit(
        model, roadmaps, anchor, inside, endpoint, face, avoid=tuple(charts.values())
    )
    alternatives = []
    if challenge:
        for opening in graph['openings']:
            if opening['id'] == opening_id:
                continue
            patch = graph['patches'][opening['patch_ids'][0]]
            different_point = _xyz(patch['witness_nm'])
            different_inside = _inside_endpoint(model, roadmaps[0], different_point)
            alternative = _route_to_exit(
                model,
                roadmaps,
                anchor,
                different_inside,
                different_point,
                patch['atom_indices'],
            )
            alternatives.append(
                dict(
                    opening_id=opening['id'],
                    component_id=opening['component_id'],
                    position_nm=list(map(str, different_point)),
                    source_triangle=patch['atom_indices'],
                    status='certified' if alternative else 'unresolved',
                    route=alternative,
                )
            )
    return dict(
        schema=SCHEMA,
        case=CASE,
        pdb_sha256=digest,
        input_arrays_sha256=matched,
        probe_nm=str(model.probe),
        selected_atoms=len(model.atoms),
        opencastp=original,
        discrepancies=discrepancy,
        mouths=mouths,
        common_anchor_nm=list(map(str, anchor)),
        common_opening_id=opening_id,
        common_opening_patch_count=len(graph['openings'][opening_id - 1]['patch_ids']),
        common_hull_ray=certify_exit(model, [endpoint], face),
        direct_anchor_to_exit=clearance(model, [anchor, endpoint]),
        common_anchor_route=primary,
        reported_triangles_intersected_by_anchor_route=crossed,
        branched_channel_triangles_bypass=branch_bypass,
        all_reported_triangles_bypass=bypass,
        alternative_openings=alternatives,
        hull_surface=_surface_links(model, topo, graph, opening_id, backend),
        roadmaps=[
            dict(spacing_nm=str(r.spacing), vertices=len(r.grid), edges=len(r.pairs))
            for r in roadmaps
        ],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--backend', choices=('rust', 'python'), default='rust')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--skip-alternative-openings', action='store_true')
    args = parser.parse_args()
    data = run(args.backend, challenge=not args.skip_alternative_openings)
    if args.output:
        content = (json.dumps(data, indent=2, sort_keys=True) + '\n').encode()
        with args.output.open('xb') as handle:
            handle.write(gzip.compress(content, mtime=0))
    elif json.loads(json.dumps(data)) != json.loads(
        gzip.decompress(RECEIPT.read_bytes())
    ):
        raise ArithmeticError('The replay changed the 2PK4 exit evidence')
    print(
        CASE,
        len(data['mouths']),
        sum(bool(row.get('common_exit_route')) for row in data['mouths']),
        bool(data['all_reported_triangles_bypass']),
        [row['opening_id'] for row in data['alternative_openings'] if row['route']],
    )
