"""Trace a wet feature's wall and atomic contact areas to the captured sites."""

from collections import defaultdict
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from .core.probe_regions import ProbeAtlas
from .core.region_contacts import _region_contacts
from .core.region_volume import _power_parts
from .core.region_walls import _cell_walls, _partition_walls
from .face_contacts import _checked_graph
from .feature_depth import _parent
from .feature_volume import _wet_carriers
from .identity import _digest
from .opening_areas import _measurement


def _areas(rows):
    """Sum both surfaces independently before outward binary64 conversion."""
    wall_lo = wall_hi = contact_lo = contact_hi = F(0)
    for (lo, hi), (inner, outer) in rows:
        wall_lo += lo
        wall_hi += hi
        contact_lo += inner
        contact_hi += outer
    return dict(
        wall=_measurement((wall_lo, wall_hi)),
        contact=_measurement((contact_lo, contact_hi)),
    )


@attributed('component_analysis')
def _feature_wall_areas(data, feature):
    areas, _, _ = _measure(data, feature)
    return areas


def _measure(data, feature, *, include_contacts=False):
    """Stream wall areas, retaining one carrier at a time for optional contacts."""
    _, key = _checked_graph(data)
    graph, comp = _parent(data, feature)
    network = data.network
    probe = data.dfn.query.probe_radius
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    source = list(map(int, network.atom_indices_map))
    if len(set(source)) != len(atlas.xyz) or len(atlas.sites) != len(atlas.xyz):
        raise ValueError(
            'Wall ownership requires distinct atomic centers and source IDs'
        )
    if any(r <= 0 for r in atlas.radii):
        raise ValueError('Wall ownership requires positive expanded radii')
    if include_contacts and (probe <= 0 or any(r <= 0 for r in network.atom_radii)):
        raise ValueError('Physical contacts require positive atom and probe radii')
    selected = set(comp['region_ids'])
    by_atom: dict[int, dict[int, tuple[tuple[F, F], tuple[F, F]]]] = defaultdict(dict)
    regions = {}
    contacts = {}
    for tid, ids, atoms, members in _wet_carriers(network, graph, comp):
        if include_contacts:
            cells = list(_power_parts(atlas, ids, graph, members))
            walls = _partition_walls(atlas, cells, members)
            contacts.update(_region_contacts(atlas, ids, cells, walls, selected))
        else:
            walls = _cell_walls(atlas, ids, graph, members)
        for rid, parts in walls.items():
            if rid not in selected:
                continue
            rows = {}
            for i, pair in parts.items():
                # The same limiting direction hits the physical atom at R
                # and the center wall at R + probe. Scale before aggregation.
                factor = (F(network.atom_radii[i]) * atlas.scale / atlas.radii[i]) ** 2
                areas = pair, (pair[0] * factor, pair[1] * factor)
                rows[source[i]] = areas
                by_atom[source[i]][rid] = areas
            regions[rid] = dict(
                tetrahedron_id=tid,
                atom_indices=list(atoms),
                witness_nm=list(graph['nodes'][rid]['witness_nm']),
                atoms={i: _areas([pair]) for i, pair in sorted(rows.items())},
                **_areas(rows.values()),
            )
    if not regions or regions.keys() != selected:
        raise ValueError('Incomplete wet wall support')
    areas_view = dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=comp['id'],
        component_key=comp['component_key'],
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        result_key=key,
        structure_index=getattr(data.input_context, 'structure_index', None),
        method='spherical_power_edge_flux',
        probe_radius=puw.quantity(probe, 'nm'),
        atoms={
            i: dict(region_ids=sorted(rows), **_areas(rows.values()))
            for i, rows in sorted(by_atom.items())
        },
        regions=regions,
        source_attribution=data.attribution,
        **_areas(pair for rows in by_atom.values() for pair in rows.values()),
    )
    return areas_view, atlas, contacts
