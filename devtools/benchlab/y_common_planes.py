"""Compare mouth-anchored transverse sections of the two reduced Y cuts."""

import argparse
import gzip
import json
from collections.abc import Callable
from fractions import Fraction as F
from functools import cache, partial
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import y_cut_extent as geometry
from devtools.benchlab import y_cut_study as source
from devtools.benchlab.junction_walk_study import CASE
from devtools.benchlab.section_persistence import edge_cover, prove_split, throughout
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.verify._interval import _exact, _Interval, _outward
from devtools.reference_validator.verify.geometry import contains, volume
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import dot

PRIOR = '95c04897467a470b6498d6a5680eff3580c96a553f3cd092eb093eb3b2d77757'
PLANS = {
    'common_planes_protocol.md': 'bd98e3a3bc45568fec6e5b88597ce0e09366cebb763bbd71c7c904d6cfa4d047',
    'section_limit_protocol.md': 'd10b8cde9ebf7154b79be01e9e8bb5af42a42df1d9e5d5c0d9d4a28dc1f4bf50',
}
CUTS = ('ascending_ties', 'descending_ties')
SPACINGS = {**source.SPACINGS, '0.01': F(1, 1000)}
STEP = F(1, 20)


def _read(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError('Changed Y observations')
    return json.loads(gzip.decompress(raw))


def load_prior() -> dict:
    """Bind this follow-up to the original cuts and both written protocols."""
    for name, digest in PLANS.items():
        if sha256((CASE / name).read_bytes()).hexdigest() != digest:
            raise ValueError('Changed Y protocol')
    return _read(CASE / 'cut_extent_v1.json.gz', PRIOR)


def shared_pair(other: F, opening: F, spacing: F, pieces: Callable[[F], int]) -> dict:
    """Scan outward on the mouth grid, strictly clear of competing support."""
    if spacing <= 0:
        raise ValueError('Expected positive spacing')
    start = opening - ((opening - other) // spacing + 1) * spacing
    return geometry.first_pair(start, spacing, other, opening, pieces)


def bracket(a: F, b: F, pieces: Callable[[F], int]) -> dict:
    """Locate one transition candidate, retaining every sample for review."""
    samples = []

    def count(h):
        n = pieces(h)
        samples.append(dict(level_nm=str(h), pieces=n))
        return n

    failed = dict(status='unresolved', samples=samples)
    if a >= b or (count(a), count(b)) != (2, 1):
        return failed
    for _ in range(32):
        h = (a + b) / 2
        n = count(h)
        if n == 1:
            b = h
        elif n == 2:
            a = h
        else:
            return failed
    if b - a >= F(1, 10**9):
        return failed
    return dict(status='bracketed', bounds_nm=[str(a), str(b)], samples=samples)


def _support(bounds, arm, n):
    i = next(i for i, x in enumerate(n) if x)
    ends = {
        j: bounds[j][i][1] if n[i] > 0 else _exact(0) - bounds[j][i][0]
        for j in bounds.keys() - arm
    }
    low = max(x.lower for x in ends.values())
    high = max(x.upper for x in ends.values())
    outer = _outward(_Interval(low, high), 48)
    return dict(
        competitors=sorted(j for j, x in ends.items() if x.upper >= low),
        other_nm=str(high),
        lo_nm=str(outer.lower),
        test_nm=str(outer.upper + F(1, 1 << 48)),
    )


def _directions(graph, slab, candidates, prior):
    offsets = {a.source_id: i for i, a in enumerate(slab.model.atoms)}
    bounds = {
        r['id']: geometry.free_bounds(
            slab.atlas, tuple(sorted(offsets[i] for i in r['atom_indices']))
        )
        for r in graph['regions']
    }
    directions: dict[int, tuple] = {}
    for o in graph['openings']:
        k = o['id']
        tips = [
            slab.model.atoms[offsets[i]].center
            for j in o['patch_ids']
            for i in graph['patches'][j]['atom_indices']
        ]
        cuts = {}
        for name in CUTS:
            cut = candidates[name]
            old = prior['cuts'][name]
            gate = old['grids']['1']['gates'][str(k)]
            n = tuple(gate['normal'])
            opening = min(dot(p, n) for p in tips)
            (arm,) = [set(a['regions']) for a in cut['residual'] if a['mouths'] == [k]]
            support = _support(bounds, arm, n)
            if (
                gate['other_nm'] != support['other_nm']
                or F(gate['opening_nm']) != opening
                or old['regions'] != cut['zones'][0]
                or (name != CUTS[0] and (n, opening) != directions[k][:2])
            ):
                raise ValueError('Changed residual arm or direction')
            cuts[name] = support
            directions[k] = (n, opening, cuts)
    return directions


def _limit(checked, n, opening, cuts, pieces):
    @cache
    def persistence(a, b):
        return throughout(checked, n, a, b)

    for support in cuts.values():
        low, start = F(support['lo_nm']), F(support['test_nm'])
        if start + STEP >= opening:
            return dict(status='short_arm')
        support.update(
            endpoint_counts=[pieces(h) for h in (low, start, start + STEP)],
            original=persistence(low, start + STEP),
        )
    left = min(F(c['lo_nm']) for c in cuts.values())
    right = max(F(c['test_nm']) for c in cuts.values())
    result = dict(status='unresolved', normal=n, opening_nm=str(opening), support=cuts)
    if all(c['endpoint_counts'][1:] == [2, 1] for c in cuts.values()):
        search = bracket(right, right + STEP, pieces)
        result.update(search=search)
        if search['status'] != 'bracketed':
            return result
        a, b = map(F, search['bounds_nm'])
        if b + STEP >= opening:
            return result
        # Preserve both failed sufficient tests even when a stronger
        # chord graph subsequently proves the same interval.
        lower = prove_split(checked, n, left, a)
        upper = persistence(b, b + STEP)
        result.update(sheet=lower, spine=upper)
        if lower['status'] != 'proved':
            lower = edge_cover(checked, n, left, a, 'split')
        if upper['status'] != 'proved':
            upper = edge_cover(checked, n, b, b + STEP, 'connected')
    else:
        a, b = left, right
        lower = dict(status='proved', basis='exclusive_support')
        upper = persistence(b, b + STEP)
    result.update(bounds_nm=[str(a), str(b)], exclusion=lower, persistence=upper)
    if lower['status'] == upper['status'] == 'proved' and b - a < F(1, 10**9):
        result['status'] = 'bounded'
    return result


def _compare(slab, directions, limits, sections):
    @cache
    def measure(box):
        return _outward(_exact(1000) * geometry.volume_nm3(slab, box), 80)

    @cache
    def reconstruct(signature):
        gates = {k: dict(normal=n, gate_nm=h) for k, n, h in signature}
        return geometry.reconstruction(slab, gates)

    rows: dict[str, dict] = {}
    boxes = {}
    grids = list(SPACINGS)
    if all(x['status'] == 'bounded' for x in limits.values()):
        grids.append('limit')
    for label in grids:
        trials: dict[str, dict] = {}
        item: dict = dict(cuts=trials)
        rows[label] = item
        for name in CUTS:
            gates = {}
            for k, (n, opening, support) in directions.items():
                if label == 'limit':
                    pair = dict(gate_nm=limits[k]['bounds_nm'][1])
                else:
                    pair = shared_pair(
                        F(support[name]['other_nm']),
                        opening,
                        SPACINGS[label],
                        partial(sections, n),
                    )
                gates[k] = dict(normal=n, **pair)
            box, ownership = reconstruct(
                tuple((k, g['normal'], g['gate_nm']) for k, g in gates.items())
            )
            row = trials[name] = dict(gates=gates, **ownership)
            if box:
                boxes[label, name] = box
                row.update(
                    box_nm=[list(map(str, p)) for p in (box.lower, box.upper)],
                    volume_A3=source._volume(measure(box)),
                )
        if all((label, name) in boxes for name in CUTS):
            a, b = (boxes[label, name] for name in CUTS)
            item['difference_A3'] = source._volume(
                geometry.compare_boxes(a, b, measure)
            )
            if label == 'limit':
                # Both limiting supports must lie between the same two
                # nested boxes. The full shell also covers blocked space.
                low, high = list(a.lower), list(a.upper)
                for limit in limits.values():
                    n = limit['normal']
                    i = next(i for i, x in enumerate(n) if x)
                    (high if n[i] > 0 else low)[i] = n[i] * F(limit['bounds_nm'][0])
                inner = source.Box(point(low), point(high))
                shell = 1000 * (volume(a) - volume(inner))
                if a != b or not 0 <= shell < F(1, 10**6):
                    raise ArithmeticError('Unresolved boundary layers')
                item['shell_A3'] = str(shell)
    return rows, boxes


def _evaluate(prior, rows, boxes):
    for (label, name), box in boxes.items():
        ev = prior['cuts'][name]['evaluation']
        rows[label]['cuts'][name].update(
            contains_origin=contains(box, source._decode(ev['held_out']['point_nm'])),
            contains_distal={
                k: contains(box, source._decode(v['distal']['point_nm']))
                for k, v in ev['arms'].items()
            },
        )
    bend = source.observe(source.BEND, backend='python')
    control = dict(
        public=bend['graph']['public'],
        criteria=bend['evaluation']['criteria'],
        arms=[
            [b['terminal_arms'] for b in c['bands']]
            for c in bend['graph']['components']
        ],
    )
    if json.loads(json.dumps(control)) != prior['bend']:
        raise ValueError('Changed bend control')
    return control


@attributed('dfnd', route='benchlab')
def study(certificate: Path | None = None) -> dict:
    """Check the common planes against the frozen, independently checked Y."""
    prior = load_prior()
    graph, weights, candidates = source.frozen()
    model, _ = source.input_profile(source.Y)
    data, public = source._receive(model, graph)
    proof = (
        source.topology_certificate(model)
        if certificate is None
        else source._source(certificate, source.SOURCES[source.Y])
    )
    checked = source.CellSections(model, proof)
    witnesses = source.check_witness_partitions(data.dfn.region_graph, checked.checker)
    total = source._sum(weights.values())
    if (
        model.digest != prior['model_sha256']
        or record_digest(proof) != prior['topology_sha256']
        or json.loads(json.dumps(public)) != prior['public']
        or witnesses != prior['witnesses']
        or total.lower > F(prior['total_A3'][1])
        or total.upper < F(prior['total_A3'][0])
    ):
        raise ValueError('Changed model, graph or volume identity')
    slab = source.SlabExits(
        model, lambda p: source._opening(graph, source.locate(data, p))
    )
    directions = _directions(graph, slab, candidates, prior)

    @cache
    def sections(n, h):
        return len(checked.cut(point([h * x for x in n]), n).parts)

    limits = {
        k: _limit(checked, n, opening, cuts, partial(sections, n))
        for k, (n, opening, cuts) in directions.items()
    }
    rows, boxes = _compare(slab, directions, limits, sections)
    bend = _evaluate(prior, rows, boxes)
    return dict(
        schema='topomt.benchlab.y-common-planes/1',
        protocols=PLANS,
        prior_sha256=PRIOR,
        model_sha256=model.digest,
        topology_sha256=record_digest(proof),
        public=public,
        witnesses=witnesses,
        limits=limits,
        comparisons=rows,
        bend=bend,
        center_passes={
            k: c['evaluation']['criteria']['location_within_tolerance']
            for k, c in prior['cuts'].items()
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output path')
    source._write(args.output, study(args.certificate))
