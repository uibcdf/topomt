"""Resolve local probe-body reach on the original strict face inventory."""

from collections import defaultdict
from fractions import Fraction as F

from topomt._ackredit import attributed

from .core.beach import _decide
from .core.probe_regions import ProbeAtlas
from .core.region_volume import _power_parts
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


@attributed('component_analysis')
def _local_beaches(data, topo, feature, *, piece_id, region_id, max_cuts):
    if type(max_cuts) is not int or not 0 <= max_cuts <= 16:
        raise ValueError('Expected an integer max_cuts from 0 through 16')
    view = _inventory(data, topo, feature)
    probe = view['probe_radius_nm']
    if probe <= 0:
        raise ValueError('Local beach existence requires a positive probe radius')
    cells, pieces = view.pop('cells'), view.pop('pieces')
    groups = _selected(cells, pieces, set(view['region_ids']), piece_id, region_id)
    network, graph = data.network, data.dfn.region_graph
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    checked_dry = set()
    shores = {}
    for tid, requests in groups.items():
        wet = tuple(sorted(map(int, network.tetra_atoms[tid])))
        # Include every sibling to verify the original labels even when
        # only one parent and one local region were requested.
        parts = list(_power_parts(atlas, wet, graph, cells[tid]['region_ids']))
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
    view.update(method='local_power_cell_bounds', max_cuts=max_cuts, shores=shores)
    return view
