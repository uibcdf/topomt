"""Measure a single feature's coverage of a selected wet–dry polygon."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._sweep import _measurement
from .core.beach import _decide, _shore_normal
from .core.body_sweep import _source
from .core.shore_area import _integrate
from .core.shore_reach import _box, _separation2
from .feature_beaches import _partitions, _support


def _groups(atlas, partitions, wet, dry, polygon, probe, source_depth):
    """Exclude certified misses before gathering candidate centers per cell."""
    target = _box(polygon)
    radius = F(probe) * atlas.scale
    groups: tuple[list, list] = ([], [])
    for ids, owners, parts in partitions:
        if _separation2(_box([atlas.xyz[i] for i in ids]), target) >= radius**2:
            continue
        remote = ids != wet
        for rid in owners:
            # Equality at the threshold contributes no area. A failed
            # search leaves the full region eligible for integration.
            decision = _decide(
                atlas,
                wet,
                dry,
                polygon,
                parts,
                rid,
                probe,
                8,
                source=ids if remote else None,
            )
            if decision['status'] in ('gap', 'excluded', 'threshold'):
                continue
            for part in parts:
                cloud = _source(atlas, part, rid, polygon, radius, source_depth)
                if cloud is not None:
                    groups[remote].append(cloud)
    return groups


@attributed('component_analysis')
def _feature_shore_areas(data, topo, feature, piece_id, depth, source_depth, max_width):
    view, requests, _, atlas = _support(
        data, topo, feature, piece_id, None, component=True
    )
    ((tid, [(did, _, polygon_nm, owners)]),) = requests.items()
    network = data.network
    wet = tuple(sorted(map(int, network.tetra_atoms[tid])))
    dry = tuple(sorted(map(int, network.tetra_atoms[did])))
    polygon = [tuple(F(x) * atlas.scale for x in p) for p in polygon_nm]
    _shore_normal(atlas, wet, dry, polygon)
    if atlas._build(dry).pieces:
        raise ValueError('DFND dry neighbor admits a probe center')
    partitions = _partitions(
        network, data.dfn.region_graph, atlas, set(view['region_ids'])
    )
    probe = view['probe_radius_nm']
    groups = _groups(atlas, partitions, wet, dry, polygon, probe, source_depth)
    values = _integrate(polygon, F(probe) * atlas.scale, groups, depth)
    width = None if max_width is None else F(puw.get_value(max_width, to_unit='nm**2'))
    view.update(
        method='adaptive_shore_coverage',
        piece_id=piece_id,
        wet_tetrahedron_id=tid,
        dry_tetrahedron_id=did,
        polygon_nm=polygon_nm,
        local_region_ids=owners,
        depth=depth,
        source_depth=source_depth,
        max_width=max_width,
        leaves=values.pop('leaves'),
    )
    for key, bounds in values.items():
        view[key] = _measurement(bounds, atlas.scale, width)
    return view
