"""Accumulate a wet parent's probe sweep across disjoint dry targets."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as F
from heapq import heappop, heappush
from math import ceil

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._sweep import _measurement, _sum_bounds
from .core.body_sweep import _source
from .core.dry_sweep import _integrate_cell
from .core.mesh_seams import _check_single_cover
from .core.region_volume import _atan_root
from .core.shore_reach import _GRID, _box, _projectable, _separated, _separation2
from .dry_sweep import _dry_cells
from .feature_beaches import _partitions, _support
from .feature_volume import _outward


def _targets(data, atlas, dry, *, include_wet=False):
    """Complete the face inventory's partition check and verify all dry rows."""
    network = data.network
    graph = data.dfn.region_graph
    if graph['domain'] != 'closed_atomic_center_hull':
        raise ValueError('Expected the closed atomic-center hull')
    # The inventory has checked every flat row and paired internal faces,
    # including seams with different triangulations, on this entire mesh.
    solid = {
        tid: tuple(sorted(map(int, network.tetra_atoms[tid])))
        for tid, cell in enumerate(graph['cells'])
        if cell['rule'] != 'flat'
    }
    _check_single_cover(atlas, solid.values())
    targets = {}
    for tid in solid if include_wet else dry:
        ids = solid[tid]
        if tid in dry and atlas._build(ids).pieces:
            raise ValueError('DFND dry target admits a probe center')
        order = sorted(ids, key=network.atom_indices_map.__getitem__)
        targets[tid] = tuple(atlas.xyz[i] for i in order)
    return targets


def _candidates(atlas, partitions, targets, radius, source_depth):
    sources = (
        ([atlas.xyz[i] for i in ids], owners, parts)
        for ids, owners, parts in partitions
    )
    return _assign_candidates(atlas, sources, targets, radius, source_depth)


def _assign_candidates(atlas, sources, targets, radius, source_depth):
    """Build each source tree once and assign it to all nearby targets."""
    points = {i: _projectable(t) for i, t in targets.items()}
    boxes = {i: _box(x) for i, x in points.items()}
    ordered = sorted(boxes, key=lambda i: boxes[i][0][0])
    starts = [boxes[i][0][0] for i in ordered]
    margin = ceil(radius * _GRID) + 2
    radius2 = radius**2
    clouds: dict[int, list] = {i: [] for i in targets}
    for vertices, owners, parts in sources:
        box = _box(_projectable(vertices))
        stop = bisect_right(starts, box[0][1] + margin)
        near = [
            i
            for i in ordered[:stop]
            if boxes[i][0][1] + margin >= box[0][0]
            and _separation2(box, boxes[i]) < margin**2
        ]
        if not near:
            continue
        for rid in owners:
            for part in parts:
                cloud = _source(atlas, part, rid, None, radius, source_depth)
                if cloud is None:
                    continue
                extent = _box(cloud.outer)
                for i in near:
                    if _separation2(extent, boxes[i]) >= margin**2:
                        continue
                    if not _separated(cloud.outer, points[i], radius2):
                        clouds[i].append(cloud)
    return clouds


def _refine(ids, measure, limit, *, depth, max_steps):
    """Prioritize full width, then cell reach, within a single step budget."""
    bounds: dict[int, tuple[F, F]] = {}
    levels = {}
    heap: list[tuple[F, int]] = []
    steps = []

    def update(i, d):
        lo, hi = measure(i, d)
        if i in bounds:
            old = bounds[i]
            lo, hi = max(old[0], lo), min(old[1], hi)
            steps.append((i, d))
        if lo > hi:
            raise ArithmeticError('Incompatible DFND dry sweep intervals')
        bounds[i] = (lo, hi)
        levels[i] = d
        if d < depth and lo < hi:
            heappush(heap, (lo - hi, i))

    for i in ids:
        update(i, min(3, depth))
    total = _sum_bounds(bounds.values())
    width_steps = 0
    while heap and len(steps) < max_steps:
        _, i = heappop(heap)
        old = bounds[i]
        # Use the same outward endpoints and width as the public record.
        lo, hi = _outward(*total)
        if F(hi) - F(lo) > limit(total):
            width_steps += 1
        elif old[0]:
            continue
        update(i, min(depth, levels[i] + 3))
        total = (total[0] + bounds[i][0] - old[0], total[1] + bounds[i][1] - old[1])
    return dict(
        bounds=bounds,
        levels=levels,
        union=total,
        refinements=steps,
        width_steps=width_steps,
        undecided=sorted(i for i, (a, b) in bounds.items() if a == 0 < b),
    )


def _survey(targets, clouds, radius, scale, depth, max_steps, width):
    """Keep exact nm³ endpoints through the complete dry sum."""
    unit = scale**3
    sizes: dict[int, F] = {}
    dry_volume = F(0)

    def measure(i, d):
        nonlocal dry_volume
        result = _integrate_cell(targets[i], radius, (clouds[i],), d)
        if i not in sizes:
            sizes[i] = result['total'][0] / unit
            dry_volume += sizes[i]
        lo, hi = result['union']
        return lo / unit, hi / unit

    # pi = 4 atan(1). The lower bound keeps the volume cap conservative.
    probe_cap = 16 * _atan_root(F(1))[0] * (radius / scale) ** 3 / 3

    def limit(total):
        if width is not None:
            return width
        lower = F(_outward(*total)[0])
        target = min(dry_volume / 100, lower / 10, probe_cap)
        return F(_outward(target, target)[0])

    result = _refine(targets, measure, limit, depth=depth, max_steps=max_steps)
    result.update(sizes=sizes, dry_volume=dry_volume, target=limit(result['union']))
    return result


def _report(view, dry, requests, result):
    """Expose every target once, partitioned by incidence on this parent."""
    pieces = defaultdict(list)
    for rows in requests.values():
        for tid, pid, _, _ in rows:
            pieces[tid].append(pid)

    def volume(bounds, width=None):
        return _measurement(bounds, 1, width, dimension=3)

    def exact(size):
        return volume((size, size))

    cells = {}
    for tid, (lo, hi) in result['bounds'].items():
        cells[tid] = dict(
            atom_indices=list(dry[tid]),
            shore_ids=sorted(pieces.get(tid, [])),
            depth=result['levels'][tid],
            total=exact(result['sizes'][tid]),
            union=volume((lo, hi)),
            reach='reached' if lo else 'unresolved' if hi else 'excluded',
        )

    def subtotal(incident):
        return volume(
            _sum_bounds(
                pair
                for i, pair in result['bounds'].items()
                if (i in pieces) == incident
            )
        )

    union = volume(result['union'], result['target'])
    if view['max_width'] is None and union['status'] != 'exact':
        union['volume'] = None
    view.update(
        cells=cells,
        union=union,
        total=exact(result['dry_volume']),
        with_shore=subtotal(True),
        without_shore=subtotal(False),
        target_width=puw.quantity(float(result['target']), 'nm**3'),
        refinements=result['refinements'],
        width_steps=result['width_steps'],
        undecided=result['undecided'],
    )
    return view


@attributed('component_analysis')
def _feature_past_beach_volume(
    data, topo, feature, depth, source_depth, max_steps, max_width
):
    view, requests, _, atlas = _support(data, topo, feature, None, None, component=True)
    dry = _dry_cells(data, view['result_key'])
    targets = _targets(data, atlas, dry)
    radius = F(view['probe_radius_nm']) * atlas.scale
    parts = _partitions(
        data.network, data.dfn.region_graph, atlas, set(view['region_ids'])
    )
    clouds = _candidates(atlas, parts, targets, radius, source_depth)
    width = None if max_width is None else F(puw.get_value(max_width, to_unit='nm**3'))
    result = _survey(targets, clouds, radius, atlas.scale, depth, max_steps, width)
    view.update(
        method='adaptive_past_beach_volume',
        depth=depth,
        source_depth=source_depth,
        max_steps=max_steps,
        max_width=max_width,
    )
    return _report(view, dry, requests, result)
