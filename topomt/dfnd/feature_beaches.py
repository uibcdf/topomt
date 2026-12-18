"""Resolve probe-body reach on the original strict face inventory."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import chain

from topomt._ackredit import attributed

from .core.beach import _decide
from .core.probe_regions import Partition, ProbeAtlas
from .core.region_volume import _power_parts
from .core.shore_reach import _envelope, _extend
from .face_contacts import _inventory


def _selected(cells, pieces, members, piece_id, region_id):
    """Group by wet carrier to reconstruct each partition once per query."""
    if region_id is not None and (
        type(region_id) is not int or region_id not in members
    ):
        raise ValueError('Expected a region of the selected DFND parent')
    if piece_id is not None and (
        type(piece_id) is not int
        or piece_id not in pieces
        or pieces[piece_id]['kind'] != 'shore'
    ):
        raise ValueError('Expected a shore piece of the selected DFND parent')
    selected = members if region_id is None else {region_id}
    groups = defaultdict(list)
    for pid, piece in pieces.items():
        if piece['kind'] != 'shore' or (piece_id is not None and pid != piece_id):
            continue
        wet, dry = [side['tetrahedron_id'] for side in piece['sides']]
        if cells[wet]['state'] == 'dry':
            wet, dry = dry, wet
        owners = [i for i in cells[wet]['region_ids'] if i in selected]
        if owners:
            groups[wet].append((dry, pid, piece['polygon_nm'], owners))
        elif piece_id is not None:
            raise ValueError('The selected region is not incident on this shore')
    return groups


@dataclass
class _RegionSource:
    ids: tuple[int, ...]
    corners: list
    box: tuple
    parts: list
    outer: tuple
    trials: tuple


def _partitions(network, graph, atlas, members):
    """Check finite joins and reuse each sibling partition within one query."""
    joined = Partition(members)
    seams = defaultdict(list)
    for seam in graph['seams']:
        for rid in seam['region_ids']:
            seams[rid].append(seam)
    for row in chain(graph['patches'], graph['seams']):
        if len(row['region_ids']) != 2:
            continue
        a, b = row['region_ids']
        if (a in members) != (b in members):
            raise ValueError('DFND passage crosses finite parents')
        if a in members:
            joined.join(a, b)
    if len(joined.groups()) != 1:
        raise ValueError('Expected a connected finite DFND component')
    for tid in sorted({graph['nodes'][rid]['tetrahedron_id'] for rid in members}):
        ids = tuple(sorted(map(int, network.tetra_atoms[tid])))
        siblings = graph['cells'][tid]['region_ids']
        parts = list(_power_parts(atlas, ids, graph, siblings, seams=seams))
        yield ids, [rid for rid in siblings if rid in members], parts


def _sources(network, graph, atlas, members):
    sources = {}
    for ids, owners, parts in _partitions(network, graph, atlas, members):
        corners = [atlas.xyz[i] for i in ids]
        for rid in owners:
            box, outer, trials = _envelope(atlas, parts, rid)
            sources[rid] = _RegionSource(ids, corners, box, parts, outer, trials)
    return sources


def _support(data, topo, feature, piece_id, region_id, *, component):
    view = _inventory(data, topo, feature)
    probe = view['probe_radius_nm']
    if probe <= 0:
        raise ValueError('Probe-body reach requires a positive probe radius')
    cells, pieces = view.pop('cells'), view.pop('pieces')
    members = set(view['region_ids'])
    groups = _selected(cells, pieces, members, piece_id, region_id)
    network, graph = data.network, data.dfn.region_graph
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    if component:
        view['sources'] = {}
        for rid in view['region_ids']:
            tid = graph['nodes'][rid]['tetrahedron_id']
            view['sources'][rid] = dict(
                tetrahedron_id=tid, atom_indices=cells[tid]['atom_indices']
            )
    return view, groups, cells, atlas


def _measure(data, topo, feature, piece_id, region_id, max_cuts, *, component):
    if type(max_cuts) is not int or not 0 <= max_cuts <= 16:
        raise ValueError('Expected an integer max_cuts from 0 through 16')
    view, groups, cells, atlas = _support(
        data, topo, feature, piece_id, region_id, component=component
    )
    probe = view['probe_radius_nm']
    members = set(view['region_ids'])
    network, graph = data.network, data.dfn.region_graph
    sources = _sources(network, graph, atlas, members) if component and groups else None
    checked_dry = set()
    shores = {}
    for tid, requests in groups.items():
        wet = tuple(sorted(map(int, network.tetra_atoms[tid])))
        # Include every sibling to verify the original labels even when
        # only one parent and one local region were requested.
        if sources is None:
            parts = list(_power_parts(atlas, wet, graph, cells[tid]['region_ids']))
        else:
            first = next(r for r in cells[tid]['region_ids'] if r in members)
            parts = sources[first].parts
        for did, pid, polygon_nm, owners in requests:
            dry = tuple(sorted(map(int, network.tetra_atoms[did])))
            if did not in checked_dry:
                if atlas._build(dry).pieces:
                    raise ValueError('DFND dry neighbor admits a probe center')
                checked_dry.add(did)
            polygon = [tuple(F(v) * atlas.scale for v in q) for q in polygon_nm]
            shores[pid] = dict(
                wet_tetrahedron_id=tid,
                dry_tetrahedron_id=did,
                wet_atom_indices=cells[tid]['atom_indices'],
                dry_atom_indices=cells[did]['atom_indices'],
                polygon_nm=polygon_nm,
                regions={
                    rid: _decide(atlas, wet, dry, polygon, parts, rid, probe, max_cuts)
                    for rid in owners
                },
            )
            if sources is not None:
                _extend(atlas, sources, shores[pid], wet, dry, polygon, probe, max_cuts)
    method = 'component_power_cell_bounds' if component else 'local_power_cell_bounds'
    view.update(method=method, max_cuts=max_cuts, shores=shores)
    return view


@attributed('component_analysis')
def _local_beaches(data, topo, feature, *, piece_id, region_id, max_cuts):
    return _measure(data, topo, feature, piece_id, region_id, max_cuts, component=False)


@attributed('component_analysis')
def _shore_reach(data, topo, feature, *, piece_id, max_cuts):
    return _measure(data, topo, feature, piece_id, None, max_cuts, component=True)
