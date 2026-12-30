"""Read transverse patch support along the two measured bent-trench arms."""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt.dfnd.core.section_partition import _plane_polygon, integer_plane

PROTOCOL = 'dff428316255aba68831a016589059c97632bed1797958caeabb72a53644b6ed'
RECEIPTS = {
    'coarse': '601e2b6059ed5502c67bf63e7e8ca824e3879f572cb191d336f2044f23caa177',
    'refined': '496d491387ec1234fae5da9a978576ccb3a4a02c663a67370ef285766539d356',
}
SAMPLES = {
    'three': (F(1, 16), F(1, 2), F(15, 16)),
    'four': (F(1, 8), F(3, 8), F(5, 8), F(7, 8)),
}
Point = tuple[F, F, F]


def select_parts(rows: list[set[int]], *, every: bool) -> set[int]:
    """Combine the positive evidence from a finite nonempty set of sections."""
    if not rows:
        raise ValueError('An interval needs sampled sections')
    return set.intersection(*rows) if every else set.union(*rows)


def reached(
    starts: set[int], selected: set[int], edges: list[tuple[int, int]]
) -> set[int]:
    """Follow actual portals between parts that already have support."""
    if not starts <= selected:
        raise ValueError('The original chain must be included')
    neighbors = defaultdict(set)
    for a, b in edges:
        if a in selected and b in selected:
            neighbors[a].add(b)
            neighbors[b].add(a)
    pending = list(starts)
    seen = set(starts)
    while pending:
        new = neighbors[pending.pop()] - seen
        seen.update(new)
        pending.extend(new)
    return seen


def _placed_inside(
    model: Model,
    start: Point,
    centre: Point,
    cuts: tuple[sections.Cut, ...],
    signs: tuple[int, ...],
) -> Point:
    """Move a boundary witness into the section while preserving free connectivity."""
    if not point_is_free(model, start):
        raise ArithmeticError('A planar witness is blocked by the atomic model')
    if sections._signs(start, cuts) == signs:
        return start
    for exponent in range(1, 33):
        candidate = sections._interpolate(start, centre, F(1, 1 << exponent))
        if sections._signs(candidate, cuts) == signs and segment_is_free(
            model, start, candidate
        ):
            return candidate
    raise ArithmeticError('No certified interior witness for the clipped patch')


def slice_parts(arr: sections.Arrangement, model: Model, axis: int, p: Point) -> dict:
    """Locate volume parts intersecting the measured connected planar patch."""
    geometry = arr.geometry
    atlas = geometry.atlas
    normal = sections.NORMALS[axis]
    plane = integer_plane(normal, p[axis] * atlas.scale)
    signs_at_station = sections._signs(p, arr.cuts)
    if not point_is_free(model, p) or any(
        signs_at_station[i] == 0
        for i, (direction, _) in enumerate(arr.cuts)
        if direction == axis
    ):
        raise ValueError('The measured station must clear the atoms inside the slab')
    whole = geometry.plane_support(plane)
    station_scaled = tuple(x * atlas.scale for x in p)
    selected = whole.locate_free(station_scaled)
    assignments: dict[int, list[str]] = {}
    for signs, (facets, _) in arr.sectors.items():
        if any(
            signs[i] != signs_at_station[i]
            for i, (k, _) in enumerate(arr.cuts)
            if k == axis
        ):
            continue
        polygon = _plane_polygon(facets, plane)
        if len(polygon) < 3:
            continue
        clipped = atlas.polygon(polygon)
        centre = point(
            [
                F(sum(v[i] for v in polygon), len(polygon) * atlas.scale)
                for i in range(3)
            ]
        )
        for witness in clipped.pieces:
            q = point([F(x, atlas.scale) for x in witness])
            if whole.locate_free(witness) != selected:
                continue
            q = _placed_inside(model, q, centre, arr.cuts, signs)
            part = arr.part(q, signs)
            assignments.setdefault(part, list(map(str, q)))
    if not assignments:
        raise ArithmeticError('The connected section yielded no volume witnesses')
    if 0 not in signs_at_station and arr.part(p, signs_at_station) not in assignments:
        raise ArithmeticError('The selected section lost its own station')
    return dict(
        station_nm=list(map(str, p)),
        piece_witness_nm=atlas.witnesses_nm(selected),
        parts=assignments,
    )


def _support(
    arr: sections.Arrangement, model: Model, previous: dict, routes: dict, bands: list
) -> dict:
    results = {}
    for label, path in routes.items():
        axis = 0 if label == 'cleft' else 1
        lo, hi = map(F, bands[axis])
        cuts = sorted({lo, hi} | {x for i, x in arr.cuts if i == axis and lo < x < hi})
        rows = {}
        for name, fractions in SAMPLES.items():
            slabs = []
            for a, b in pairwise(cuts):
                by_station = [
                    slice_parts(
                        arr, model, axis, sections.station(path, axis, a + f * (b - a))
                    )
                    for f in fractions
                ]
                slabs.append(dict(bounds_nm=[str(a), str(b)], sections=by_station))
            rows[name] = slabs
        results[label] = dict(chain=previous['chains'][label], layouts=rows)
    return results


def _assign(support: dict, name: str, every: bool, edges: list) -> dict[str, set[int]]:
    assigned = {}
    for label, row in support.items():
        starts = set(row['chain']['parts'])
        added = set()
        for slab in row['layouts'][name]:
            parts = [set(x['parts']) for x in slab['sections']]
            added.update(select_parts(parts, every=every))
        assigned[label] = reached(starts, starts | added, edges)
    return assigned


def _volumes(
    arr: sections.Arrangement, assigned: dict, sectors: dict, cores: dict
) -> dict:
    cleft, groove = assigned['cleft'], assigned['groove']
    groups = dict(
        cleft_only=cleft - groove,
        groove_only=groove - cleft,
        overlap=cleft & groove,
        outside=set(arr.parts) - cleft - groove,
    )
    total = sections._interval_sum(arr.parts, arr.parts)
    measures = {k: sections._interval_sum(ids, arr.parts) for k, ids in groups.items()}
    far = [i for i in groove if sectors[i] == '0,1']
    return dict(
        parts={k: sorted(v) for k, v in groups.items()},
        volume_nm3={k: coverage._pair(v) for k, v in measures.items()},
        shares={
            k: coverage._pair(coverage.share(v, total)) for k, v in measures.items()
        },
        cores={
            name: sections._core(arr, core, assigned[name])
            for name, core in cores.items()
        },
        groove_far_end_nm3=coverage._pair(sections._interval_sum(far, arr.parts)),
    )


def study(layout: str) -> dict:
    """Replay one established partition and bind the transverse witnesses."""
    if (
        sha256(
            (
                trench.ROOT / 'devguide/DFND/bent_trench_transverse_support_protocol.md'
            ).read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The reserved transverse-support protocol changed')
    course, prior, routes, stations = sections._inputs()
    original = _read(coverage.CASE / f'sections_{layout}_v1.json.gz', RECEIPTS[layout])
    if layout == 'refined':
        for axis, label in enumerate(('cleft', 'groove')):
            lo, hi = map(F, prior['bands_nm'][axis])
            s = sections.station(routes[label], axis, (lo + hi) / 2)
            stations.append((s, sections.NORMALS[axis]))
    model = trench.fixture()
    topo, raw = trench._capture(model, 'python')
    before = _state(topo, raw)
    registry = topo.to_records()
    if (
        model.digest != course['reference']['model_sha256']
        or before != original['state']
    ):
        raise ArithmeticError('The original capture changed')
    arr = sections.Arrangement(topo, stations)
    if arr.records != original['planes'] or any(
        arr.track(path) != original['chains'][name] for name, path in routes.items()
    ):
        raise ArithmeticError('The transverse support changed the measured chain')
    sectors = sections._check_original(arr, prior)
    support = _support(arr, model, original, routes, prior['bands_nm'])
    edges = [tuple(row['part_ids']) for row in arr.portals.values()]
    trials = {}
    for name, fractions in SAMPLES.items():
        rows: dict = dict(fractions=list(map(str, fractions)))
        for rule in ('any', 'every'):
            assigned = _assign(support, name, rule == 'every', edges)
            rows[rule] = _volumes(arr, assigned, sectors, prior['reference']['cores'])
        trials[name] = rows
    if registry != topo.to_records() or before != _state(topo, raw):
        raise ArithmeticError(
            'The section trial changed the registered parent or graphs'
        )
    return dict(
        schema='topomt.benchlab.bent-trench-transverse-support/1',
        protocol_sha256=PROTOCOL,
        chain_sha256=RECEIPTS[layout],
        layout=layout,
        trials=trials,
        support=support,
        part_count=len(arr.parts),
        state=before,
        parent=prior['public']['parent'],
        opening=prior['public']['opening'],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--layout', choices=tuple(RECEIPTS), default='coarse')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.layout))
