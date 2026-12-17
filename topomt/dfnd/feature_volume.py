"""Resolve an on-demand strict center volume from a registered feature."""

from fractions import Fraction
from itertools import product
from math import inf, nextafter

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import _containing_cells, _local_region
from .core.probe_regions import ProbeAtlas
from .core.region_volume import _cell_integrals
from .face_contacts import _checked_graph
from .feature_depth import _parent
from .identity import _digest


def _outward(lower, upper):
    lo, hi = float(lower), float(upper)
    if lo > lower:
        lo = nextafter(lo, -inf)
    if hi < upper:
        hi = nextafter(hi, inf)
    return lo, hi


def _measurement(bounds):
    """Round the endpoints outwards only after the rational reduction."""
    lower, upper = bounds
    lower = max(Fraction(), lower)
    lo, hi = _outward(lower, upper)
    resolved = lo > 0 and Fraction(hi) - Fraction(lo) <= Fraction(1, 10**12)
    return dict(
        volume=puw.quantity(float((lower + upper) / 2), 'nm**3') if resolved else None,
        interval=(puw.quantity(lo, 'nm**3'), puw.quantity(hi, 'nm**3')),
        status='bounded' if resolved else 'unresolved',
    )


def _centroid_bounds(volume, first):
    """Divide signed global integrals only after summing the selected regions."""
    if volume[0] <= 0 or volume[1] - volume[0] > Fraction(1, 10**12):
        return None
    box = []
    for moment in first:
        if moment[1] - moment[0] > Fraction(1, 10**12):
            return None
        ratios = [m / v for m, v in product(moment, volume)]
        lo, hi = _outward(min(ratios), max(ratios))
        if Fraction(hi) - Fraction(lo) > Fraction(1, 10**9):
            return None
        box.append((lo, hi))
    return box


def _location(data, atlas, bounds, component_id):
    """Certify the complete box before using one interior point for ownership."""
    box = [tuple(Fraction(x) * atlas.scale for x in pair) for pair in bounds]
    clear = True
    for i in atlas.sites:
        nearest = farthest = 0
        for (lo, hi), c in zip(box, atlas.xyz[i], strict=True):
            nearest += max(lo - c, c - hi, 0) ** 2
            farthest += max(hi - c, c - lo) ** 2
        if farthest <= atlas.weights[i]:
            return 'blocked', None
        clear &= nearest > atlas.weights[i]
    if not clear:
        return 'unresolved', None

    # All corners in the convex hull imply containment of the entire box.
    mesh = data.network.tetra_atoms
    for corner in product(*box):
        if next(_containing_cells(atlas, mesh, corner), None) is None:
            return 'unresolved', None
    graph = data.dfn.region_graph
    point = tuple((lo + hi) / 2 for lo, hi in box)
    owners = set()
    for tid, atoms, _ in _containing_cells(atlas, mesh, point):
        members = graph['cells'][tid]['region_ids']
        rid = _local_region(atlas, atoms, point, graph['nodes'], members)
        if rid is None:
            return 'unresolved', None
        owners.add(graph['nodes'][rid]['component_id'])
    if len(owners) != 1:
        return 'unresolved', None
    owner = owners.pop()
    return ('free' if owner == component_id else 'other_component'), owner


def _centroid(data, atlas, result, volume, moments):
    rid = min(result['regions'])
    witness = result['regions'][rid]['witness_nm']
    record = dict(
        status='unresolved',
        coordinates=None,
        interval=None,
        location='unresolved',
        component_id=None,
        witness_region_id=rid,
        witness=puw.quantity(list(map(Fraction, witness)), 'nm'),
    )
    if result['status'] == 'bounded':
        box = _centroid_bounds(volume, moments)
        if box is not None:
            location, owner = _location(data, atlas, box, result['component_id'])
            record.update(
                status='bounded',
                coordinates=puw.quantity([(lo + hi) / 2 for lo, hi in box], 'nm'),
                interval=tuple(
                    puw.quantity(list(end), 'nm') for end in zip(*box, strict=True)
                ),
                location=location,
                component_id=owner,
            )
    return record


def _wet_carriers(network, graph, comp):
    """Check each original cell and include siblings before filtering by owner."""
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
        yield tid, ids, atoms, members


@attributed('component_analysis')
def _feature_volume(data, feature, *, include_centroid=False):
    _, key = _checked_graph(data)
    graph, comp = _parent(data, feature)
    network = data.network
    probe = data.dfn.query.probe_radius
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    selected = set(comp['region_ids'])
    regions = {}
    total_lo = total_hi = Fraction()
    first = [(Fraction(), Fraction())] * 3
    for tid, ids, atoms, members in _wet_carriers(network, graph, comp):
        bounds, moments = _cell_integrals(
            atlas, ids, graph, members, first=include_centroid
        )
        for rid, pair in bounds.items():
            if rid not in selected:
                continue
            total_lo += pair[0]
            total_hi += pair[1]
            if include_centroid:
                for axis, (lo, hi) in enumerate(moments[rid]):
                    lower, upper = first[axis]
                    first[axis] = lower + lo, upper + hi
            regions[rid] = dict(
                tetrahedron_id=tid,
                atom_indices=list(atoms),
                witness_nm=list(graph['nodes'][rid]['witness_nm']),
                **_measurement(pair),
            )
    if not regions or regions.keys() != selected:
        raise ValueError('Incomplete wet volume support')
    result = dict(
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
    if include_centroid:
        result['centroid'] = _centroid(data, atlas, result, (total_lo, total_hi), first)
    return result
