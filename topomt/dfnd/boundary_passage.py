"""Test finite connectivity between two parts of the atomic-center hull."""

from collections import defaultdict

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._component_graph import _distances
from .feature_depth import _openings
from .identity import _digest
from .mouth_profile import _crossing_kernel
from .volume_balance import _checked_parents, _reporting


def _patch_passage(data, side_a, side_b):
    """Intersect finite owners before any exterior link, including shared openings."""
    graph = data.dfn.region_graph
    if (
        not graph
        or graph['domain'] != 'closed_atomic_center_hull'
        or graph['contact'] != 'strict_positive_clearance'
    ):
        raise ValueError('Expected a strict shared_faces query on the center hull')
    patches = graph['patches']
    selected: tuple[set[int], set[int]] = set(), set()
    for i, side in enumerate((side_a, side_b)):
        for pid in side:
            if (
                type(pid) is not int
                or not 0 <= pid < len(patches)
                or not patches[pid]['on_hull']
            ):
                raise ValueError(f'Invalid free hull patch ID: {pid!r}')
            selected[i].add(pid)
    if not selected[0].isdisjoint(selected[1]):
        raise ValueError('Passage requires disjoint sets of hull patches')

    # An opening can wrap around several sides. Preserve its incidence on
    # each side, then intersect finite owners before any link to OCEAN.
    sides: list[list[dict]] = [[], []]
    remaining = selected[0] | selected[1]
    for opening in graph['openings']:
        cid = opening['component_id']
        for pid in opening['patch_ids']:
            if pid not in selected[0] and pid not in selected[1]:
                continue
            owners = {
                graph['nodes'][rid]['component_id']
                for rid in patches[pid]['region_ids']
            }
            if pid not in remaining or owners != {cid}:
                raise ValueError('Inconsistent hull patch ownership')
            remaining.remove(pid)
            sides[0 if pid in selected[0] else 1].append(
                dict(patch_id=pid, opening_id=opening['id'], component_id=cid)
            )
    if remaining:
        raise ValueError('Missing hull patch ownership')
    left, right = ({p['component_id'] for p in side} for side in sides)
    common = sorted(left & right)
    status = 'connected' if common else 'separate'
    if not left or not right:
        status = 'empty_side'
    return dict(
        result_key=data.dfn.parameters['result_key'],
        probe_radius_nm=data.dfn.query.probe_radius,
        sides=sides,
        component_ids=common,
        status=status,
        source_attribution=data.attribution,
    )


def _hull_triangles(data, graph):
    """Check the local face to source atom map, including filtered parents."""
    sites = data.network.atom_indices_map
    triangles = {}
    for link in data.raw['external_links']:
        for pid, face in zip(link['patch_ids'], link['faces'], strict=True):
            if (
                pid in triangles
                or len(face) != 3
                or not all(0 <= i < len(sites) for i in face)
            ):
                raise ValueError('Invalid DFND opening triangle')
            triangles[pid] = sorted(int(sites[i]) for i in face)
    if triangles != {
        p['id']: p['atom_indices'] for p in graph['patches'] if p['on_hull']
    }:
        raise ValueError('Inconsistent DFND hull patch triangle support')
    return triangles


def _by_atom(triangles, network, selections):
    """Select whole free patches by the original atom indices of their triangle."""
    known = set(network.atom_indices_map)
    if any(not s <= known for s in selections):
        raise ValueError('Unknown source atom index in the captured DFND selection')
    return [
        {pid for pid, face in triangles.items() if atoms.issuperset(face)}
        for atoms in selections
    ]


def _owner_views(graph, selected):
    """Group crossings once, even if a side meets many separate components."""
    views: dict[int, dict[str, list]] = {
        cid: dict(patches=[], seams=[], openings=[]) for cid in selected
    }
    for opening in graph['openings']:
        cid = opening['component_id']
        if cid in views:
            views[cid]['openings'].append(opening)
    for kind in ('patches', 'seams'):
        for record in graph[kind]:
            cid = graph['nodes'][record['region_ids'][0]]['component_id']
            if cid in views:
                views[cid][kind].append(record)
    return views


def _owners(topo, graph, sides, cutoff, registered):
    by_side: list[dict[int, set[int]]] = [defaultdict(set), defaultdict(set)]
    selected = set()
    for index, side in enumerate(sides):
        for row in side:
            by_side[index][row['component_id']].add(row['opening_id'])
            selected.add(row['patch_id'])

    owners: dict[int, dict] = {}
    touched = by_side[0].keys() | by_side[1].keys()
    if not touched:
        return owners
    views = _owner_views(graph, touched)
    for comp in graph['components']:
        cid = comp['id']
        if cid not in touched:
            continue
        view = views[cid]
        neighbors, boundary = _crossing_kernel(view, comp)
        if _distances(neighbors, {comp['region_ids'][0]}).keys() != neighbors.keys():
            raise ValueError('The selected DFND component is disconnected')
        fid = registered.get(cid)
        feature = topo[fid] if fid is not None else None
        # The opening table refers to global patch IDs, even in a local view.
        support = dict(patches=graph['patches'], openings=view['openings'])
        openings = _openings(topo, feature, support, comp, boundary)
        a, b = by_side[0][cid], by_side[1][cid]
        owners[cid] = dict(
            component_key=comp['component_key'],
            feature_id=fid,
            feature_type=feature.feature_type if feature is not None else None,
            reporting=_reporting(comp, fid, cutoff),
            openings=openings,
            shared_opening_ids=sorted(a & b),
            other_opening_ids=sorted(openings.keys() - a - b),
            other_patch_ids=sorted(
                pid
                for op in openings.values()
                for pid in op['patch_ids']
                if pid not in selected
            ),
        )
    return owners


@attributed('component_analysis')
def _boundary_passage(topo, side_a, side_b, by):
    data = getattr(topo, 'dfnd', None)
    if data is None:
        raise ValueError('A captured DFND shared_faces result is required')
    graph, _, cutoff, registered = _checked_parents(data, topo)
    triangles = _hull_triangles(data, graph)
    selected = [set(side_a), set(side_b)]
    patches = _by_atom(triangles, data.network, selected) if by == 'atom' else selected
    result = _patch_passage(data, *patches)
    result.update(
        by=by,
        selection=[sorted(s) for s in selected],
        structure_index=getattr(data.input_context, 'structure_index', None),
        mesh_key=_digest(
            'mesh', (data.network.substrate_key, data.network.tetra_atoms)
        ),
        probe_radius=puw.quantity(result.pop('probe_radius_nm'), 'nm'),
        components=_owners(topo, graph, result['sides'], cutoff, registered),
    )
    return result
