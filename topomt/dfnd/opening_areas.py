"""Resolve a strict parent's physical opening areas without counting interior passages."""

from fractions import Fraction as F

import numpy as np

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import _local_region
from .core.opening_area import _patch_areas
from .core.probe_regions import ProbeAtlas, height
from .face_contacts import _checked_graph, _index_passages, _side
from .feature_depth import _openings, _parent
from .feature_volume import _outward
from .identity import _digest
from .mouth_profile import _crossing_kernel


def _measurement(bounds):
    """Separate a verified sealed parent from an unresolved positive area."""
    lower, upper = bounds
    if lower == upper == 0:
        status = 'exact'
    else:
        lower = max(F(0), lower)
        status = 'bounded'
    lo, hi = _outward(lower, upper)
    if status != 'exact' and (lo <= 0 or F(hi) - F(lo) > F(1, 10**12)):
        status = 'unresolved'
    return dict(
        status=status,
        area=puw.quantity(float((lower + upper) / 2), 'nm**2')
        if status != 'unresolved'
        else None,
        interval=(puw.quantity(lo, 'nm**2'), puw.quantity(hi, 'nm**2')),
    )


def _sum(pairs):
    lower = upper = F(0)
    for lo, hi in pairs:
        lower += lo
        upper += hi
    return lower, upper


def _exterior_faces(network, atlas, graph, carriers):
    """Exclude paired solid faces, then test exact support of the remaining planes."""
    cells = graph['cells']
    solid = np.array([cell['rule'] != 'flat' for cell in cells], dtype=bool)
    face_ids = network.face_ids_per_tet_face
    counts = np.bincount(face_ids[solid].ravel())
    for tid in carriers:
        ids = tuple(sorted(map(int, network.tetra_atoms[tid])))
        cell = cells[tid]
        if (
            not solid[tid]
            or cell['tetrahedron_id'] != tid
            or cell['atom_indices']
            != sorted(int(network.atom_indices_map[i]) for i in ids)
        ):
            raise ValueError('Inconsistent DFND opening carrier')
        candidates = np.flatnonzero(counts[face_ids[tid]] == 1)
        if not len(candidates):
            continue
        planes = atlas.planes(ids)
        for index in candidates:
            k = int(index)
            face = tuple(map(int, network.face_atom_keys_per_tet_face[tid, k]))
            # Opposite diagonals also leave unpaired triangles, but atoms
            # on both sides of their plane rule out exterior exposure.
            if all(height(planes[face], p) <= 0 for p in atlas.xyz):
                yield tid, ids, k, face


def _measure_patches(network, atlas, graph, comp):
    """Check every hull face of the selected carriers, including blocked faces."""
    passages = _index_passages(graph)
    records, bounds = {}, {}
    for tid, ids, k, face in _exterior_faces(
        network, atlas, graph, comp['tetrahedron_ids']
    ):
        members = graph['cells'][tid]['region_ids']
        side = _side(network, (tid, k))
        incidents = passages.get(((tid, tuple(side['atom_indices'])),), [])
        support = atlas._build(face)
        # Patch IDs follow sorted witnesses within each source triangle.
        # Match every sibling before filtering for this owner.
        if len(incidents) != len(support.pieces):
            raise ValueError('Incomplete DFND hull patch support')
        selected = {}
        for hit, point in zip(incidents, support.pieces, strict=True):
            if atlas.witnesses_nm(point) != hit['witness_nm']:
                raise ValueError('Inconsistent DFND hull patch witness')
            (rid,) = hit['region_ids']
            if _local_region(atlas, ids, point, graph['nodes'], members) != rid:
                raise ValueError('Inconsistent DFND hull patch owner')
            if hit['component_id'] == comp['id']:
                (pid,) = hit['patch_ids']
                selected[point] = pid
                records[pid] = dict(
                    **side,
                    region_id=rid,
                    opening_id=hit['opening_id'],
                    witness_nm=hit['witness_nm'],
                )
        if selected:
            areas = _patch_areas(atlas, face, support)
            bounds.update({pid: areas[key] for key, pid in selected.items()})
    return records, bounds


@attributed('component_analysis')
def _feature_opening_areas(data, topo, feature):
    _, key = _checked_graph(data)
    graph, comp = _parent(data, feature)
    _, boundary = _crossing_kernel(graph, comp)
    openings = _openings(topo, feature, graph, comp, boundary)
    network = data.network
    probe = data.dfn.query.probe_radius
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    records, bounds = _measure_patches(network, atlas, graph, comp)
    if bounds.keys() != {pid for row in openings.values() for pid in row['patch_ids']}:
        raise ValueError('DFND opening patches disagree with the exterior geometry')
    for pid, row in records.items():
        row.update(_measurement(bounds[pid]))
    for opening in graph['openings']:
        if opening['component_id'] == comp['id']:
            row = openings[opening['id']]
            row['external_link_key'] = opening['external_link_key']
            row.update(_measurement(_sum(bounds[pid] for pid in row['patch_ids'])))
    return dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=comp['id'],
        component_key=comp['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        probe_radius=puw.quantity(probe, 'nm'),
        method='planar_power_edge_flux',
        openings=openings,
        patches=records,
        source_attribution=data.attribution,
        **_measurement(_sum(bounds.values())),
    )
