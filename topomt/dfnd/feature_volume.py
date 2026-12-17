"""Resolve an on-demand strict center volume from a registered feature."""

from fractions import Fraction
from math import inf, nextafter

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from .core.probe_regions import ProbeAtlas
from .core.region_volume import _cell_volumes
from .face_contacts import _checked_graph
from .feature_depth import _parent
from .identity import _digest


def _measurement(bounds):
    """Round the endpoints outwards only after the rational reduction."""
    lower, upper = bounds
    lower = max(Fraction(), lower)
    lo, hi = float(lower), float(upper)
    if lo > lower:
        lo = nextafter(lo, -inf)
    if hi < upper:
        hi = nextafter(hi, inf)
    resolved = lo > 0 and Fraction(hi) - Fraction(lo) <= Fraction(1, 10**12)
    return dict(
        volume=puw.quantity(float((lower + upper) / 2), 'nm**3') if resolved else None,
        interval=(puw.quantity(lo, 'nm**3'), puw.quantity(hi, 'nm**3')),
        status='bounded' if resolved else 'unresolved',
    )


@attributed('component_analysis')
def _feature_volume(data, feature):
    _, key = _checked_graph(data)
    graph, comp = _parent(data, feature)
    network = data.network
    probe = data.dfn.query.probe_radius
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    selected = set(comp['region_ids'])
    regions = {}
    total_lo = total_hi = Fraction()
    for tid in comp['tetrahedron_ids']:
        ids = tuple(sorted(map(int, network.tetra_atoms[tid])))
        cell = graph['cells'][tid]
        atoms = sorted(int(network.atom_indices_map[i]) for i in ids)
        members = cell['region_ids']
        if (
            cell['tetrahedron_id'] != tid
            or atoms != cell['atom_indices']
            or any(graph['nodes'][r]['tetrahedron_id'] != tid for r in members)
        ):
            raise ValueError('Inconsistent wet carrier support')
        bounds = _cell_volumes(atlas, ids, graph, members)
        for rid, pair in bounds.items():
            if rid not in selected:
                continue
            total_lo += pair[0]
            total_hi += pair[1]
            regions[rid] = dict(
                tetrahedron_id=tid,
                atom_indices=list(atoms),
                witness_nm=list(graph['nodes'][rid]['witness_nm']),
                **_measurement(pair),
            )
    if not regions or regions.keys() != selected:
        raise ValueError('Incomplete wet volume support')
    return dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=comp['id'],
        component_key=comp['component_key'],
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        result_key=key,
        structure_index=getattr(data.input_context, 'structure_index', None),
        method='power_edge_flux',
        probe_radius=puw.quantity(probe, 'nm'),
        regions=regions,
        source_attribution=data.attribution,
        **_measurement((total_lo, total_hi)),
    )
