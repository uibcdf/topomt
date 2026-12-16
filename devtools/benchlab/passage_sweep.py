"""Check the complete dry contribution of one wet parent on a frozen passage."""

from dataclasses import dataclass
from fractions import Fraction as F
from heapq import heappop, heappush

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.component_shore_reach import _verified_regions
from devtools.benchlab.passage_banks import (
    FOLDER,
    GROOVE,
    INPUTS,
    PROTOCOL,
    TUBE,
    _receive,
)
from devtools.benchlab.sweep_precision import _cut_volume
from devtools.benchlab.swept_component import _dry_support, _target_sources
from devtools.benchlab.swept_union import _check_target_depth, _precision, _Source
from devtools.reference_validator.model import Tetrahedron
from devtools.reference_validator.verify._interval import _exact, _Interval, _pi
from devtools.reference_validator.verify.geometry import volume
from topomt._ackredit import attributed
from topomt.dfnd.data import DFNDData

_ARCHIVES = {
    GROOVE: (2.2, '9c28b52b2e669f67dae09c116a4ca8457a8160f330c533779205c093ca74cd4b'),
    TUBE: (1.4, 'b1df29e423b9f7b3608af7ea72bc4a78792c6d02c125c2eb42691f399f729e6c'),
}


@dataclass(frozen=True)
class _Prepared:
    """Retain the selected component and all disjoint targets, including zeros."""

    component_id: int
    probe: F
    targets: dict[int, tuple[Tetrahedron, list[_Source]]]
    shore_cells: frozenset[int]


def _prepare(model, data, component_id, *, coverage=None):
    graph = data.raw['region_graph']
    parents = [c for c in graph['components'] if c['id'] == component_id]
    if len(parents) != 1:
        raise ValueError('Expected a unique component ID')
    members = parents[0]['region_ids']
    dry = _dry_support(model, data, coverage=coverage)
    regions = _verified_regions(model, graph)
    select = _target_sources(model, regions, members, 0)
    shores = frozenset(
        r['tetrahedron_id']
        for r in data.raw['dry_interfaces']
        if r['interface_kind'] == 'shore'
        and not set(members).isdisjoint(r['target_region_ids'])
    )
    if not shores.issubset(dry):
        raise ValueError('Unknown dry shore carrier')
    targets = {i: (cell, select(cell)) for i, cell in dry.items()}
    return _Prepared(component_id, model.probe, targets, shores)


def _inputs(case):
    """Bind a positive-area query to archived dry coverage by atom quadruplet."""
    radius, digest = _ARCHIVES[case]
    filename = f'passage_{case}_{round(10 * radius)}_v1.json.gz'
    saved = _read(FOLDER / filename, digest)
    model, original, source, _ = _receive(case, radius, 'python')
    if (
        saved['source'] != source
        or saved['protocol'] != PROTOCOL
        or saved['input_sha256'] != INPUTS[case, radius]
    ):
        raise ValueError('Changed passage input')
    evidence = saved['graph']
    proofs = dict(zip(map(tuple, evidence['tets']), evidence['coverage'], strict=True))
    if len(proofs) != len(evidence['tets']):
        raise ValueError('Duplicate dry support')
    query = original.dfn.query.replace(dry_adjacency='positive_area')
    raw = original.network.get_topography(query=query, backend='python', workers=1)
    data = DFNDData(original.network, raw)
    return model, data, proofs, F(evidence['dry_nm3'])


_UNIT_SPHERE_LOWER = _pi(32).lower * 4 / 3


def _budget(dry, probe, lower):
    """Cap total width by 1% dry, 10% swept and one probe volume in nm³."""
    return min(dry / 100, lower / 10, _UNIT_SPHERE_LOWER * probe**3)


def _survey(prepared, *, depths=(3, 6, 9, 12), max_steps=20):
    """Prioritize the total width, then resolve individual signs within budget."""
    if type(max_steps) is not int or max_steps < 0:
        raise ValueError('Expected a nonnegative limit on refinement steps')
    for depth in depths:
        _check_target_depth(depth)
    if not depths or any(a >= b for a, b in zip(depths, depths[1:])):
        raise ValueError('Expected increasing target depths')
    dry = sum((volume(t) for t, _ in prepared.targets.values()), F())
    bounds: dict[int, _Interval] = {}
    heap: list[tuple[F, int, int]] = []
    steps: list[tuple[int, int]] = []

    def update(i, level):
        cell, sources = prepared.targets[i]
        estimate = _cut_volume(cell.vertices, prepared.probe, sources, depths[level])
        row = estimate['cut']
        if level:
            # Different partitions can tighten opposite ends of the interval.
            old = bounds[i]
            row = row.clip(old.lower, old.upper)
            steps.append((i, depths[level]))
        bounds[i] = row
        if level + 1 < len(depths) and row.lower < row.upper:
            heappush(heap, (row.lower - row.upper, i, level + 1))

    for i in prepared.targets:
        update(i, 0)
    initial = bounds.copy()
    total = sum(bounds.values(), _exact(0))
    limit = _budget(dry, prepared.probe, total.lower)
    width_steps = 0
    while heap and len(steps) < max_steps:
        _, i, level = heappop(heap)
        old = bounds[i]
        if total.upper - total.lower > limit:
            width_steps += 1
        elif old.lower:
            # The heap contains only positive widths. A zero lower bound
            # can still hide penetration too small to drive the total.
            continue
        update(i, level)
        total = _Interval(
            total.lower - old.lower + bounds[i].lower,
            total.upper - old.upper + bounds[i].upper,
        )
        limit = _budget(dry, prepared.probe, total.lower)
    return dict(
        component_id=prepared.component_id,
        dry_nm3=dry,
        initial=initial,
        by_cell=bounds,
        steps=steps,
        width_steps=width_steps,
        undecided=[i for i, a in bounds.items() if a.lower == 0 < a.upper],
        **_precision(total, limit),
    )


@attributed('geometry', route='benchlab', retain=False)
def _passage(case):
    """Record one complete SciPy passage and the two stages of its audit."""
    model, data, proofs, dry = _inputs(case)
    (parent,) = data.raw['region_graph']['components']
    prepared = _prepare(model, data, parent['id'], coverage=proofs)
    result = _survey(prepared, max_steps=250)
    return _record(case, model, data, prepared, dry, result)


def _record(case, model, data, prepared, dry, result):
    """Bind reported intervals to mesh rows, source sites and dry hop depths."""
    if dry != result['dry_nm3'] or result['bounds'] != sum(
        result['by_cell'].values(), _exact(0)
    ):
        raise ValueError('Inconsistent passage volumes')
    cells = data.raw['region_graph']['cells']
    depths = {
        i: d
        for bank in data.dfn.components.dry
        for i, d in bank.wet_depth_by_tetrahedron.items()
    }
    if set(depths) != prepared.targets.keys() or prepared.shore_cells != {
        i for i, d in depths.items() if d == 0
    }:
        raise ValueError('Inconsistent shore or dry depth support')
    xyz = {a.source_id: a.center for a in model.atoms}
    rows = []
    for i, (cell, sources) in sorted(prepared.targets.items()):
        atoms = sorted(cells[i]['atom_indices'])
        if cell.vertices != tuple(xyz[j] for j in atoms):
            raise ValueError('Changed dry cell identity')
        initial, final = result['initial'][i], result['by_cell'][i]
        rows.append(
            [
                i,
                atoms,
                depths[i],
                len(sources),
                str(initial.lower),
                str(initial.upper),
                str(final.lower),
                str(final.upper),
            ]
        )
    return dict(
        schema='topomt.passage-sweep/1',
        case=case,
        model_sha256=model.digest,
        coverage_sha256=_ARCHIVES[case][1],
        probe_nm=str(model.probe),
        component_id=prepared.component_id,
        dry_nm3=str(dry),
        width_steps=result['width_steps'],
        steps=[list(s) for s in result['steps']],
        status=result['status'],
        rows=rows,
    )
