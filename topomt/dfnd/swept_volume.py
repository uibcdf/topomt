"""Bound the selected probe-body union on the complete captured hull."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._sweep import _measurement, _sum_bounds
from .core.dry_sweep import _integrate_cell
from .core.probe_regions import ProbeAtlas
from .core.region_volume import _partition_integrals
from .dry_sweep import _dry_cells
from .face_contacts import _inventory
from .feature_beaches import _partitions
from .feature_depth import _openings, _parent
from .mouth_profile import _crossing_kernel
from .past_beach import _candidates, _targets


def _owners(data, topo, features, cells):
    """Keep the registered source regions separate even on a split carrier."""
    owners = {}
    seen: set[int] = set()
    for feature in features:
        graph, comp = _parent(data, feature)
        _openings(topo, feature, graph, comp, _crossing_kernel(graph, comp)[1])
        if seen.intersection(comp['region_ids']):
            raise ValueError('Repeated DFND source component')
        seen.update(comp['region_ids'])
        sources = {}
        for rid in comp['region_ids']:
            tid = graph['nodes'][rid]['tetrahedron_id']
            sources[rid] = dict(
                tetrahedron_id=tid, atom_indices=cells[tid]['atom_indices']
            )
        owners[feature.feature_id] = dict(
            feature_id=feature.feature_id,
            feature_type=feature.feature_type,
            component_id=comp['id'],
            component_key=comp['component_key'],
            region_ids=list(comp['region_ids']),
            sources=sources,
        )
    return owners


def _measured_parts(data, atlas, owner, centers):
    """Integrate all siblings once, retaining only selected IDs in the sweep."""
    graph = data.dfn.region_graph
    members = set(owner['region_ids'])
    for ids, selected, parts in _partitions(data.network, graph, atlas, members):
        if selected[0] not in centers:
            tid = owner['sources'][selected[0]]['tetrahedron_id']
            siblings = graph['cells'][tid]['region_ids']
            bounds, _ = _partition_integrals(atlas, parts, siblings)
            centers.update(
                {rid: (max(F(0), lo), hi) for rid, (lo, hi) in bounds.items()}
            )
        yield ids, selected, parts


def _cell(vertices, radius, depth, unit, clouds, center_by_owner):
    """Intersect the sweep bounds with inclusion of every admissible center."""
    result = _integrate_cell(
        vertices, radius, list(clouds.values()), depth, by_owner=True
    )

    def volume(pair, lower=F(0)):
        lo, hi = pair
        lo, hi = max(lo / unit, lower), hi / unit
        if lo > hi:
            raise ArithmeticError('DFND sweep excludes admissible center volume')
        return lo, hi

    center = _sum_bounds(center_by_owner.values())
    by_feature = {}
    for key, group in zip(clouds, result['by_group'], strict=True):
        own = center_by_owner[key]
        swept = volume(group['swept'], own[0])
        by_feature[key] = dict(
            center=own,
            swept=swept,
            exclusive=volume(group['exclusive'], swept[0] - group['overlap'][1] / unit),
            overlap=volume(group['overlap']),
        )
    return dict(
        leaves=result['leaves'],
        total=volume(result['total']),
        center=center,
        union=volume(result['union'], center[0]),
        overlap=volume(result['overlap']),
        by_feature=by_feature,
    )


def _summary(rows, owners, width):
    """Sum exact endpoints over disjoint cells before testing any widths."""

    def measured(records, keys):
        return {
            key: _measurement(
                _sum_bounds(r[key] for r in records), 1, width, dimension=3
            )
            for key in keys
        }

    view = measured(rows, ('total', 'center', 'union', 'overlap'))
    view['by_feature'] = {
        fid: measured(
            [r['by_feature'][fid] for r in rows],
            ('center', 'swept', 'exclusive', 'overlap'),
        )
        for fid in owners
    }
    return view


@attributed('component_analysis')
def _swept_volume(data, topo, features, depth, source_depth, max_width):
    view = _inventory(data, None, None)
    cells = view.pop('cells')
    del view['pieces']
    probe = view['probe_radius_nm']
    if probe <= 0:
        raise ValueError('Probe-body reach requires a positive probe radius')
    owners = _owners(data, topo, features, cells)
    atlas = ProbeAtlas(data.network.atom_coords, data.network.atom_radii, probe)
    dry = _dry_cells(data, view['result_key'])
    targets = _targets(data, atlas, dry, include_wet=True)
    radius = F(probe) * atlas.scale
    centers: dict[int, tuple[F, F]] = {}
    clouds = {}
    for fid, owner in owners.items():
        parts = _measured_parts(data, atlas, owner, centers)
        clouds[fid] = _candidates(atlas, parts, targets, radius, source_depth)

    rows = {}
    for tid, vertices in targets.items():
        regions = cells[tid]['region_ids']
        local = {
            fid: _sum_bounds(centers[r] for r in regions if r in owner['sources'])
            for fid, owner in owners.items()
        }
        groups = {fid: subsets[tid] for fid, subsets in clouds.items()}
        rows[tid] = _cell(vertices, radius, depth, atlas.scale**3, groups, local)

    width = None if max_width is None else F(puw.get_value(max_width, to_unit='nm**3'))
    view.update(
        method='probe_body_sweep',
        depth=depth,
        source_depth=source_depth,
        max_width=max_width,
        owners=owners,
        cells={
            tid: dict(
                atom_indices=cells[tid]['atom_indices'],
                state=cells[tid]['state'],
                region_ids=cells[tid]['region_ids'],
                leaves=row['leaves'],
                **_summary([row], owners, width),
            )
            for tid, row in rows.items()
        },
        wet=_summary([r for i, r in rows.items() if i not in dry], owners, width),
        dry=_summary([r for i, r in rows.items() if i in dry], owners, width),
        **_summary(rows.values(), owners, width),
    )
    return view
