"""Measure one parent's probe coverage on one or all incident shores."""

from dataclasses import dataclass, field
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._sweep import _measurement, _sum_bounds
from .core.beach import _decide, _shore_normal
from .core.body_sweep import _Cloud, _source
from .core.mesh_seams import _check_single_cover
from .core.shore_area import _COVERAGE, _integrate
from .core.shore_reach import _box, _envelope, _projectable, _separated, _separation2
from .feature_beaches import _partitions, _support


@dataclass
class _Shore:
    wet: tuple[int, ...]
    dry: tuple[int, ...]
    polygon: list
    box: tuple
    projected: tuple
    groups: tuple[list[_Cloud], list[_Cloud]] = field(default_factory=lambda: ([], []))


def _targets(network, atlas, requests):
    """Check each dry neighbor once but keep all distinct incident polygons."""
    targets = {}
    records = {}
    checked = set()
    for tid, rows in requests.items():
        wet = tuple(sorted(map(int, network.tetra_atoms[tid])))
        for did, pid, polygon_nm, owners in rows:
            if pid in targets:
                raise ValueError('Repeated DFND shore polygon')
            dry = tuple(sorted(map(int, network.tetra_atoms[did])))
            if did not in checked:
                if atlas._build(dry).pieces:
                    raise ValueError('DFND dry neighbor admits a probe center')
                checked.add(did)
            polygon = [tuple(F(x) * atlas.scale for x in p) for p in polygon_nm]
            _shore_normal(atlas, wet, dry, polygon)
            targets[pid] = _Shore(
                wet, dry, polygon, _box(polygon), _projectable(polygon)
            )
            records[pid] = dict(
                piece_id=pid,
                wet_tetrahedron_id=tid,
                dry_tetrahedron_id=did,
                polygon_nm=polygon_nm,
                local_region_ids=owners,
            )
    return targets, records


def _candidates(atlas, ids, parts, rid, nearby, probe, radius2):
    """Exclude only proven misses. A search without a decision stays eligible."""
    if len(nearby) > 1:
        box, outer, _ = _envelope(atlas, parts, rid)
        nearby = [
            target
            for target in nearby
            if _separation2(box, target.box) < radius2
            and not _separated(outer, target.projected, radius2)
        ]
    for target in nearby:
        decision = _decide(
            atlas,
            target.wet,
            target.dry,
            target.polygon,
            parts,
            rid,
            probe,
            8,
            source=ids if ids != target.wet else None,
        )
        if decision['status'] not in ('gap', 'excluded', 'threshold'):
            yield target


def _groups(atlas, partitions, targets, probe, source_depth):
    """Stream partitions once and keep local membership relative to each polygon."""
    radius = F(probe) * atlas.scale
    radius2 = radius**2
    for ids, owners, parts in partitions:
        box = _box([atlas.xyz[i] for i in ids])
        nearby = [t for t in targets.values() if _separation2(box, t.box) < radius2]
        if not nearby:
            continue
        for rid in owners:
            active = list(_candidates(atlas, ids, parts, rid, nearby, probe, radius2))
            if not active:
                continue
            # Share the same enclosure tree across targets. For a single
            # target the power-cell cuts can prune whole branches earlier.
            polygon = active[0].polygon if len(active) == 1 else None
            for part in parts:
                cloud = _source(atlas, part, rid, polygon, radius, source_depth)
                if cloud is None:
                    continue
                for target in active:
                    if polygon is None and _separated(
                        cloud.outer, target.projected, radius2
                    ):
                        continue
                    target.groups[ids != target.wet].append(cloud)


def _measure(
    data, topo, feature, piece_id, depth, source_depth, max_width, refine_depth=None
):
    if refine_depth is not None and refine_depth < depth:
        raise ValueError('Expected refine_depth to be at least depth')
    view, requests, _, atlas = _support(
        data, topo, feature, piece_id, None, component=True
    )
    network, graph = data.network, data.dfn.region_graph
    if piece_id is None:
        # The face inventory already verified all internal tilings. Require
        # a single solid cover before adding their disjoint polygon areas.
        _check_single_cover(
            atlas,
            (
                tuple(sorted(map(int, network.tetra_atoms[i])))
                for i, cell in enumerate(graph['cells'])
                if cell['rule'] != 'flat'
            ),
        )
    targets, records = _targets(network, atlas, requests)
    probe = view['probe_radius_nm']
    partitions = _partitions(network, graph, atlas, set(view['region_ids']))
    _groups(atlas, partitions, targets, probe, source_depth)
    width = None if max_width is None else F(puw.get_value(max_width, to_unit='nm**2'))
    radius = F(probe) * atlas.scale
    raw = {}
    refined = []
    for pid, shore in targets.items():
        level = depth
        values = _integrate(shore.polygon, radius, shore.groups, depth)
        if (
            refine_depth is not None
            and refine_depth > depth
            and any(
                values[k][0] == 0 < values[k][1] for k in ('local', 'remote', 'overlap')
            )
        ):
            # Keep both original source groups and the same fan. A narrow
            # interval can still leave the existence of a patch undecided.
            level = refine_depth
            values = _integrate(shore.polygon, radius, shore.groups, level)
            refined.append(pid)
        records[pid]['depth'] = level
        records[pid]['leaves'] = values.pop('leaves')
        raw[pid] = values
        for key, bounds in values.items():
            records[pid][key] = _measurement(bounds, atlas.scale, width)
    view.update(depth=depth, source_depth=source_depth, max_width=max_width)
    if piece_id is not None:
        return dict(view, method='adaptive_shore_coverage', **records[piece_id])

    for key in ('total', *_COVERAGE):
        bounds = _sum_bounds(row[key] for row in raw.values())
        view[key] = _measurement(bounds, atlas.scale, width)
    return dict(
        view,
        method='component_shore_coverage',
        refine_depth=refine_depth,
        refined=sorted(refined),
        shores=records,
        leaves=sum(r['leaves'] for r in records.values()),
        undecided=sorted(
            pid for pid, r in raw.items() if r['union'][0] == 0 < r['union'][1]
        ),
    )


@attributed('component_analysis')
def _feature_shore_areas(data, topo, feature, piece_id, depth, source_depth, max_width):
    return _measure(data, topo, feature, piece_id, depth, source_depth, max_width)


@attributed('component_analysis')
def _feature_shore_coverage(
    data, topo, feature, depth, refine_depth, source_depth, max_width
):
    return _measure(
        data, topo, feature, None, depth, source_depth, max_width, refine_depth
    )
