"""Attribute curved wall area and clipped structural shores to one slab piece."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import pairwise

from .core._homogeneous import _cut, cartesian, homogeneous
from .core.dry_contacts import _area_squared
from .core.probe_regions import cross, dot, sub
from .core.region_volume import _root
from .core.region_walls import _partition_walls
from .core.section_partition import integer_plane, solid_clip
from .face_contacts import _contact_pieces
from .opening_areas import _measurement, _sum
from .wall_areas import _areas


def _oriented_cell(faces):
    vertices = sorted({cartesian(p) for face in faces for p in face})
    interior = tuple(F(sum(axis), len(axis)) for axis in zip(*vertices, strict=True))
    facets = []
    for face in faces:
        ring = tuple(cartesian(p) for p in face)
        a = ring[0]
        vectors = (cross(sub(p, a), sub(q, a)) for p, q in pairwise(ring[1:]))
        normal = tuple(map(sum, zip(*vectors)))
        if not any(normal):
            continue
        if dot(normal, sub(a, interior)) < 0:
            normal, ring = tuple(-v for v in normal), ring[::-1]
        facets.append((integer_plane(normal, dot(normal, a)), ring))
    return vertices, facets


def _selected_parts(side, cells, selected):
    for i, faces in cells.items():
        labels = {
            cartesian(v): side.labels[v] for v in side.cells[i] if v in side.labels
        }
        if selected not in labels.values():
            continue
        vertices, facets = _oriented_cell(faces)
        yield i, vertices, facets, labels, None


def _curved_wall(atlas, side, cells, selected, network):
    source = list(map(int, network.atom_indices_map))
    if len(set(source)) != len(atlas.xyz) or len(atlas.sites) != len(atlas.xyz):
        raise ValueError(
            'Wall ownership requires distinct atomic centers and source IDs'
        )
    if any(r <= 0 for r in atlas.radii):
        raise ValueError('Wall ownership requires positive expanded radii')
    partitions = list(_selected_parts(side, cells, selected))
    carriers = {part[0]: cells[part[0]] for part in partitions}
    wall = _partition_walls(atlas, partitions, range(len(side.groups)))[selected]
    rows = {}
    for site, (lo, hi) in wall.items():
        factor = (F(network.atom_radii[site]) * atlas.scale / atlas.radii[site]) ** 2
        rows[source[site]] = (lo, hi), (lo * factor, hi * factor)
    return rows, carriers


def _wet_carrier_witness(network, atlas, side, cells, tid, selected):
    ids = tuple(sorted(map(int, network.tetra_atoms[tid])))
    planes = atlas.planes(ids)
    for i, faces in cells.items():
        part = faces
        for plane in planes.values():
            part = solid_clip(part, plane)
            if not part:
                break
        for p in sorted({cartesian(p) for face in part for p in face}):
            if atlas.power(p, i) > 0 and side.locate(p, i) == selected:
                return p
    return None


def _shore_inventory(data, graph, parent, openings):
    """Prepare the original structural incidence shared by queried slabs."""
    banks = {bank.component_id: bank for bank in data.dfn.components.dry}
    by_tetrahedron = {
        int(t): bid for bid, bank in banks.items() for t in bank.node_indices
    }
    if not banks:
        return {}, banks
    carriers, inventory = _contact_pieces(
        data.network, data.dfn.query.probe_radius, graph, parent, openings
    )
    source_tets = set(parent['tetrahedron_ids'])
    shores = {}
    for pid, row in inventory.items():
        if row['kind'] != 'shore':
            continue
        wet, dry = sorted(
            (r['tetrahedron_id'] for r in row['sides']),
            key=lambda tid: carriers[tid]['state'] == 'dry',
        )
        if wet in source_tets:
            shores[pid] = wet, dry, by_tetrahedron[dry], row['polygon_nm']
    return shores, banks


def _shore_records(network, inventory, atlas, side, cells, caps, selected):
    @cache
    def witness(tid):
        return _wet_carrier_witness(network, atlas, side, cells, tid, selected)

    shores = {}
    by_bank = defaultdict(dict)
    for pid, (wet, dry, bank_id, polygon_nm) in inventory.items():
        polygon = tuple(
            homogeneous(tuple(F(v) * atlas.scale for v in point))
            for point in polygon_nm
        )
        for plane in caps:
            if polygon:
                polygon = _cut(polygon, plane)
        if len(polygon) < 3:
            continue
        points = tuple(map(cartesian, polygon))
        area2 = _area_squared(points, atlas.scale)
        if not area2 or (found := witness(wet)) is None:
            continue
        lower, upper = _root(area2)
        if lower**2 == area2:
            upper = lower
        by_bank[bank_id][pid] = lower, upper
        shores[pid] = dict(
            dry_component_id=bank_id,
            dry_tetrahedron_id=dry,
            wet_tetrahedron_id=wet,
            wet_carrier_witness_nm=atlas.witnesses_nm(found),
            polygon_nm=[atlas.witnesses_nm(p) for p in points],
            area_squared_nm4=str(area2),
            area=_measurement((lower, upper)),
        )
    return shores, by_bank


def _slab_boundary(data, shore_inventory, atlas, side, cells, caps, selected):
    wall, carriers = _curved_wall(atlas, side, cells, selected, data.network)
    inventory, banks = shore_inventory
    shores, by_bank = _shore_records(
        data.network, inventory, atlas, side, carriers, caps, selected
    )
    incident = defaultdict(list)
    structural = {}
    for bid, areas in sorted(by_bank.items()):
        bank = banks[bid]
        for atom in set(bank.atom_indices).intersection(wall):
            incident[atom].append(bid)
        structural[bid] = dict(
            component_key=bank.component_key,
            shore_ids=sorted(areas),
            dry_tetrahedron_ids=sorted(
                {shores[i]['dry_tetrahedron_id'] for i in areas}
            ),
            shore_area=_measurement(_sum(areas.values())),
        )
    return dict(
        selected_piece_id=selected,
        dry_adjacency=data.dfn.query.dry_adjacency,
        wall=dict(
            **_areas(wall.values()),
            atoms={
                site: dict(**_areas([areas]), incident_dry_bank_ids=incident[site])
                for site, areas in sorted(wall.items())
            },
        ),
        shores=shores,
        dry_banks=structural,
    )
