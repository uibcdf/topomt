"""Account for supported and unassigned volume around the original bend."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_transverse_support as transverse
from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free

PROTOCOL = 'e1b76d6ab4c9433f60689b87968b396a895bd83d8e24bb1ae5f4c8a09cd24e0d'
TRANSVERSE = '807426ddb22b93517fb7a24912fc3fc366740c69edd61b10a918e5eb4666319c'


def remainder_groups(
    parts: dict, assigned: dict[str, set[int]], edges: list[tuple[int, int]]
) -> list[dict]:
    """Group unassigned parts via portals and report neighboring shape supports."""
    remaining: set[int] = set(parts)
    remaining.difference_update(*assigned.values())
    neighbors: dict[int, set[int]] = defaultdict(set)
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    groups = []
    while remaining:
        pending = [min(remaining)]
        remaining.remove(pending[0])
        group = set(pending)
        while pending:
            new = neighbors[pending.pop()] & remaining
            remaining.difference_update(new)
            group.update(new)
            pending.extend(new)
        border = set.union(*(neighbors[i] for i in group)) - group
        groups.append(
            dict(
                parts=sorted(group),
                contacts=sorted(k for k, ids in assigned.items() if border & ids),
                opening_ids=sorted({o for i in group for o in parts[i]['opening_ids']}),
            )
        )
    return groups


def _anchors(model, course):
    rows = [
        row
        for row in course['readback']['observations']
        if row['window_each_side_in_probe_radii'] == '1'
    ]
    if [r['shape'] for r in rows] != [
        'cleft_candidate',
        None,
        'groove_candidate',
        None,
    ]:
        raise ArithmeticError('The archived course no longer has the reserved gaps')
    anchors = {'narrow_end': [point((F(-31, 16), 0, F(15, 16)))]}
    for name, row in zip(('elbow', 'wide_end'), rows[1::2], strict=True):
        key = row['location']['route']
        path = [
            sections._from_record(q)
            for q in course['readback']['routes'][key]['route_nm']
        ]
        if not all(segment_is_free(model, a, b) for a, b in pairwise(path)):
            raise ArithmeticError('An unresolved route segment lost all-atom clearance')
        anchors[name] = [
            sections._interpolate(a, b, F(1, 2)) for a, b in pairwise(path)
        ]
    if not all(point_is_free(model, q) for group in anchors.values() for q in group):
        raise ArithmeticError('A shape-independent witness is blocked')
    return anchors


def _inspect(arr, assigned, edges, anchors, sectors, cores):
    result = transverse._volumes(arr, assigned, sectors, cores)
    total = sections._interval_sum(arr.parts, arr.parts)
    groups = remainder_groups(arr.parts, assigned, edges)
    owner = {i: k for k, row in enumerate(groups) for i in row['parts']}
    for row in groups:
        bounds = sections._interval_sum(row['parts'], arr.parts)
        row.update(
            volume_nm3=coverage._pair(bounds),
            share=coverage._pair(coverage.share(bounds, total)),
            witnesses=[],
            coarse_sectors=sorted({sectors[i] for i in row['parts']}),
        )
    witnesses = []
    for name, points in anchors.items():
        for p in points:
            row = dict(label=name, position_nm=list(map(str, p)))
            signs = sections._signs(p, arr.cuts)
            if 0 in signs:
                witnesses.append(dict(row, status='on_cut'))
                continue
            part = arr.part(p, signs)
            if part in owner:
                group = owner[part]
                groups[group]['witnesses'].append(name)
                row.update(status='unassigned', part=part, group=group)
            else:
                row.update(
                    status='attributed',
                    part=part,
                    support=sorted(k for k, ids in assigned.items() if part in ids),
                )
            witnesses.append(row)
    for row in groups:
        row['witnesses'] = sorted(set(row['witnesses']))
    return dict(result, remainder=groups, witnesses=witnesses)


def _slab_parts(arr, axis, lo, hi):
    positive = arr.cuts.index((axis, lo))
    negative = arr.cuts.index((axis, hi))
    return {
        i
        for i, row in arr.parts.items()
        if row['sector'][positive] == 1 and row['sector'][negative] == -1
    }


def _reference_slabs(model, arr, bounds, masks):
    reference = coverage.measure(model, bounds, 128)['volume_nm3']['sectors']
    results = {}
    for axis, (label, ids) in enumerate(masks.items()):
        intervals = [row for k, row in reference.items() if k.split(',')[axis] == '1']
        lo, hi = (sum(F(row[i]) for row in intervals) for i in (0, 1))
        volume = sections._interval_sum(ids, arr.parts)
        if not lo <= volume[0] <= volume[1] <= hi:
            raise ArithmeticError(
                'The guard slab differs from independent lattice bounds'
            )
        results[label] = dict(
            limits_nm=list(map(str, bounds[axis])),
            volume_nm3=coverage._pair(volume),
            reference_nm3=coverage._pair((lo, hi)),
        )
    return results


def _layout(topo, model, prior, routes, stations, anchors, guard=None):
    arr = sections.Arrangement(topo, stations)
    sectors = sections._check_original(arr, prior)
    chains = {label: arr.track(path) for label, path in routes.items()}
    if any(row['status'] != 'measured' for row in chains.values()):
        raise ArithmeticError('A measured run lost its verified chain')
    support = transverse._support(
        arr, model, {'chains': chains}, routes, prior['bands_nm']
    )
    edges = [tuple(row['part_ids']) for row in arr.portals.values()]
    cores = prior['reference']['cores']
    trials = {}
    reference = {}
    if guard is not None:
        masks = {k: _slab_parts(arr, i, *guard[i]) for i, k in enumerate(routes)}
        reference = _reference_slabs(model, arr, guard, masks)
    for name in transverse.SAMPLES:
        assigned = transverse._assign(support, name, True, edges)
        baseline = _inspect(arr, assigned, edges, anchors, sectors, cores)
        trials[name] = dict(baseline=baseline)
        if guard is None:
            continue
        kept = {}
        for label, selected in assigned.items():
            eligible = selected - masks[label]
            retained_chain = set(chains[label]['parts']) & eligible
            kept[label] = transverse.reached(retained_chain, eligible, edges)
        losses = {
            label: {
                reason: coverage._pair(sections._interval_sum(ids, arr.parts))
                for reason, ids in (
                    ('in_slab', selected & masks[label]),
                    ('by_connectivity', selected - masks[label] - kept[label]),
                )
            }
            for label, selected in assigned.items()
        }
        trials[name].update(
            guarded=_inspect(arr, kept, edges, anchors, sectors, cores),
            losses_nm3=losses,
        )
    return dict(
        trials=trials,
        planes=arr.records,
        guard_slabs=reference,
        part_count=len(arr.parts),
        portals=edges,
        total_nm3=coverage._pair(sections._interval_sum(arr.parts, arr.parts)),
    )


def study() -> dict:
    """Read two complete volume balances around the bend with explicit uncertainty."""
    protocol = trench.ROOT / 'devguide/DFND/bent_trench_extent_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved bent-trench extent protocol changed')
    course, prior, runs, stations = sections._inputs()
    routes = {k: runs[k] for k in ('cleft', 'groove')}
    model = trench.fixture()
    anchors = _anchors(model, course)
    topo, raw = trench._capture(model, 'python')
    before = _state(topo, raw)
    registry = topo.to_records()
    if (
        model.digest != course['reference']['model_sha256']
        or before != course['state']
        or not all(
            segment_is_free(model, a, b)
            for path in routes.values()
            for a, b in pairwise(path)
        )
    ):
        raise ArithmeticError('The original capture or a measured route changed')
    archive = _read(coverage.CASE / 'transverse_coarse_v1.json.gz', TRANSVERSE)
    coarse = _layout(topo, model, prior, routes, stations, anchors)
    for name, row in coarse['trials'].items():
        expected = archive['trials'][name]['every']
        if any(row['baseline'][k] != value for k, value in expected.items()):
            raise ArithmeticError('The four-plane attribution did not reproduce')
    x_end = F(prior['bands_nm'][0][1])
    y_start = F(prior['bands_nm'][1][0])
    guard = (x_end - model.probe / 2, x_end), (y_start, y_start + model.probe / 2)
    extra = [
        (sections.station(routes[name], i, offset), sections.NORMALS[i])
        for i, (name, offset) in enumerate(
            (('cleft', guard[0][0]), ('groove', guard[1][1]))
        )
    ]
    guarded = _layout(topo, model, prior, routes, stations + extra, anchors, guard)
    if registry != topo.to_records() or before != _state(topo, raw):
        raise ArithmeticError('The measurements changed the frozen capture')
    return dict(
        schema='topomt.benchlab.bent-trench-extent/1',
        protocol_sha256=PROTOCOL,
        transverse_sha256=TRANSVERSE,
        state=before,
        parent=archive['parent'],
        opening=archive['opening'],
        coarse=coarse,
        guarded_layout=guarded,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
