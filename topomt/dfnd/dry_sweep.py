"""Measure a wet parent's probe-body coverage inside one dry tetrahedron."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._sweep import _measurement
from .core.body_sweep import _source
from .core.dry_sweep import _integrate_cell
from .core.shore_reach import _box, _separation2
from .feature_beaches import _partitions, _support
from .identity import component_key, support_key


def _dry_cells(data, result_key):
    """Check that the dry banks partition the nonflat, center-free carriers."""
    dry = {
        i: tuple(cell['atom_indices'])
        for i, cell in enumerate(data.dfn.region_graph['cells'])
        if cell['rule'] != 'flat' and not cell['region_ids']
    }
    remaining = set(dry)
    for bank in data.dfn.components.dry:
        ids = set(bank.node_indices)
        if not ids or len(ids) != len(bank.node_indices) or not ids <= remaining:
            raise ValueError('Invalid or repeated DFND dry carrier')
        atoms = sorted(dry[i] for i in ids)
        key = support_key(atoms)
        if (
            atoms != bank.tetrahedron_support
            or key != bank.support_key
            or component_key(result_key, 'dry', key) != bank.component_key
        ):
            raise ValueError('DFND dry component support does not match the mesh')
        remaining.difference_update(ids)
    if remaining:
        raise ValueError('Incomplete DFND dry support')
    return dry


def _incident(requests, target):
    """Assign each incident wet tetrahedron one group across all its pieces."""
    shores = {}
    index: dict[int, int] = {}
    for tid, rows in requests.items():
        for did, pid, polygon, owners in rows:
            if did == target:
                index.setdefault(tid, len(index))
                shores[pid] = dict(
                    wet_tetrahedron_id=tid,
                    polygon_nm=polygon,
                    local_region_ids=owners,
                )
    return shores, index


def _groups(atlas, partitions, vertices, radius, sources, index, source_depth):
    """Keep eligible centers even when the target shares no shore with them."""
    box = _box(vertices)
    groups: list[list] = [[] for _ in range(len(index) + 1)]
    for ids, owners, parts in partitions:
        if _separation2(_box([atlas.xyz[i] for i in ids]), box) >= radius**2:
            continue
        for rid in owners:
            group = groups[index.get(sources[rid]['tetrahedron_id'], -1)]
            for part in parts:
                cloud = _source(atlas, part, rid, vertices, radius, source_depth)
                if cloud is not None:
                    group.append(cloud)
    return groups


@attributed('component_analysis')
def _feature_dry_sweep(
    data, topo, feature, tetrahedron_id, depth, source_depth, max_width
):
    view, requests, _, atlas = _support(data, topo, feature, None, None, component=True)
    dry = _dry_cells(data, view['result_key'])
    if tetrahedron_id not in dry:
        raise ValueError('Expected a full-dimensional dry tetrahedron of this mesh')
    network = data.network
    ids = tuple(sorted(map(int, network.tetra_atoms[tetrahedron_id])))
    if atlas._build(ids).pieces:
        raise ValueError('DFND dry target admits a probe center')
    vertices = tuple(
        atlas.xyz[i] for i in sorted(ids, key=network.atom_indices_map.__getitem__)
    )
    shores, index = _incident(requests, tetrahedron_id)
    radius = F(view['probe_radius_nm']) * atlas.scale
    partitions = _partitions(
        network, data.dfn.region_graph, atlas, set(view['region_ids'])
    )
    groups = _groups(
        atlas, partitions, vertices, radius, view['sources'], index, source_depth
    )
    values = _integrate_cell(vertices, radius, groups, depth)
    width = None if max_width is None else F(puw.get_value(max_width, to_unit='nm**3'))

    def measure(bounds):
        return _measurement(bounds, atlas.scale, width, dimension=3)

    for shore in shores.values():
        group = index[shore['wet_tetrahedron_id']]
        for name, bounds in values['by_group'][group].items():
            shore[name] = measure(bounds)
    view.update(
        method='adaptive_dry_sweep',
        tetrahedron_id=tetrahedron_id,
        atom_indices=list(dry[tetrahedron_id]),
        shores=shores,
        depth=depth,
        source_depth=source_depth,
        max_width=max_width,
        leaves=values['leaves'],
        total=measure(values['total']),
        union=measure(values['union']),
    )
    return view
