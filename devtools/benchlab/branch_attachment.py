"""Test how a surviving span on the radius tree attaches to the open DFN."""

import argparse
import gzip
import json
from collections import Counter
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_lineage import parent_pairs
from devtools.benchlab.four_window_chamber_reference import (
    _measure,
    _measure_with_context,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_profiles import free_volume_partition
from devtools.benchlab.local_chamber_windows import _sleeve
from devtools.benchlab.multiarm_chamber import CASE, _axis_point, _plane, reserve
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.span_history import ARMS, BUDGET, _native_owner
from devtools.benchlab.terminal_control import ORIGINAL, edited_model
from devtools.benchlab.unequal_necks import _bounds
from devtools.benchlab.window_partition import _clip_points, _clipped
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _exact, _Interval
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _partition
from topomt.dfnd.mouth_profile import _crossing_kernel, _solve_openings

PROTOCOL = 'b2a4ddf5433e71a0b39a8894718ff6b989eeff79a07b6e804f9208239b500fc0'
TREES = '662a07eef19b15134317cace92402cc77c967f8be11b3f88a074d7850f839de6'
RADII = {'original': (137, 139), 'edited': (137, 139), 'wide_inside': (139,)}
OUTCOMES = ('center', 'outer', 'ocean')
LOW, HIGH = Fraction(1, 4), Fraction(1, 2)


def _exact_hits(edges: dict, boundary: dict) -> dict:
    """Eliminate transient vertices and recover their rational harmonic values."""
    matrix = {}
    rhs = {}
    for v, neighbors in edges.items():
        rhs[v] = [Fraction(boundary[k][v]) for k in range(3)]
        matrix[v] = {u: -Fraction(w) for u, w in neighbors.items()}
        matrix[v][v] = sum(neighbors.values()) + sum(rhs[v])
    order = []
    while matrix:
        v = min(matrix, key=lambda k: (len(matrix[k]), k))
        row = matrix.pop(v)
        diagonal = row.pop(v)
        if diagonal <= 0:
            raise ValueError('Unreachable absorbing boundary')
        order.append((v, row, diagonal))
        for u in row:
            factor = matrix[u].pop(v) / diagonal
            for w, value in row.items():
                matrix[u][w] = matrix[u].get(w, 0) - factor * value
            rhs[u] = [a - factor * b for a, b in zip(rhs[u], rhs[v], strict=True)]
    solved: dict[int, tuple] = {}
    for v, row, diagonal in reversed(order):
        solved[v] = tuple(
            (rhs[v][i] - sum(w * solved[u][i] for u, w in row.items())) / diagonal
            for i in range(3)
        )
    return solved


def first_hits(
    neighbors: dict, ocean: Counter, center: set[int], outer: set[int]
) -> dict:
    """Stop on either target or hull escape, counting each free crossing once."""
    if (
        not center
        or not outer
        or center & outer
        or not (center | outer) <= neighbors.keys()
    ):
        raise ValueError('Expected two nonempty disjoint target footprints')
    active = neighbors.keys() - center - outer
    result = {}
    for group in _partition(neighbors, active):
        edges: dict[int, Counter] = {}
        boundary: dict[int, Counter] = {i: Counter() for i in range(3)}
        for v in group:
            edges[v] = Counter()
            if ocean[v]:
                boundary[2][v] = ocean[v]
            for u, w in neighbors[v].items():
                if neighbors[u][v] != w or w <= 0 or v == u:
                    raise ValueError('Expected symmetric positive crossing counts')
                if u in active:
                    edges[v][u] = w
                else:
                    boundary[0 if u in center else 1][v] += w
        exact = _exact_hits(edges, boundary)
        numeric = _solve_openings(edges, {i: c for i, c in boundary.items() if c})
        for v, values in exact.items():
            if (
                sum(values) != 1
                or min(values) < 0
                or any(
                    abs(float(p) - (numeric[i][v][1] if i in numeric else 0)) > 1e-10
                    for i, p in enumerate(values)
                )
            ):
                raise ArithmeticError(
                    'Exact and sparse absorption probabilities disagree'
                )
        result.update(exact)
    return result


def _preference(a, b):
    if a.lower > b.upper:
        return 'inward'
    if b.lower > a.upper:
        return 'outward'
    return 'unresolved'


def _average(fields, weights):
    # Use p = hit / (hit + miss) with opposing bounds on the two masses.
    probs = []
    for i in range(3):
        yes = sum((w * _exact(fields[v][i]) for v, w in weights.items()), _exact(0))
        no = sum((w * _exact(1 - fields[v][i]) for v, w in weights.items()), _exact(0))
        probs.append(
            _Interval(
                yes.lower / (yes.lower + no.upper), yes.upper / (yes.upper + no.lower)
            )
        )
    return dict(
        preference=_preference(*probs[:2]),
        **{k: _bounds(p.lower, p.upper) for k, p in zip(OUTCOMES, probs, strict=True)},
    )


def summarize(fields: dict, volume: dict[int, _Interval]) -> dict:
    """Compare equal node starts with volume-weighted starts on the same support."""
    if not volume or any(w.lower <= 0 for w in volume.values()):
        raise ValueError('Each starting node must have proven positive volume')
    uniform = _average(fields, dict.fromkeys(volume, _exact(1)))
    weighted = _average(fields, volume)
    return dict(
        uniform=uniform,
        volume=weighted,
        preference=uniform['preference']
        if uniform['preference'] == weighted['preference']
        else 'unresolved',
    )


def _carriers(graph):
    ids = {c['tetrahedron_id']: tuple(c['atom_indices']) for c in graph['cells']}
    carriers = {n['id']: ids[n['tetrahedron_id']] for n in graph['nodes']}
    if len(set(carriers.values())) != len(carriers):
        raise ValueError('Cannot allocate volume on a split large-probe carrier')
    return carriers


def _launch(parts: dict, parents: dict, source: set) -> dict:
    weights: dict[int, _Interval] = {}
    for child, weight in parts.items():
        if weight.upper == 0:
            continue
        if child not in source or weight.lower <= 0:
            raise ValueError('Unresolved or misplaced branch volume')
        v = parents[child]
        weights[v] = weights.get(v, _exact(0)) + weight
    return weights


def _walk(groups, edges, ocean, weights):
    center, first, outer = (groups[k] for k in ('center', 'first', 'outer'))
    if center & outer or first & (center | outer):
        return dict(status='overlap', preference='unresolved')
    hits = first_hits(edges, ocean, center, outer)
    if not weights.keys() <= first:
        raise ValueError('Starts must lie on the first footprint')
    return dict(
        status='measured',
        direct={
            k: sum(n for i in first for j, n in edges[i].items() if j in groups[k])
            for k in ('center', 'outer')
        },
        starts={
            i: dict(volume_nm3=_bounds(w.lower, w.upper), hits=list(map(str, hits[i])))
            for i, w in sorted(weights.items())
        },
        **summarize(hits, weights),
    )


def _model(name, numerator):
    if name not in RADII or numerator not in RADII[name]:
        raise ValueError('Unregistered branch experiment')
    if (
        sha256((CASE / 'branch_attachment_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The attachment protocol changed')
    base = (
        edited_model()
        if name == 'edited'
        else reserve(tighter_north=name == 'original')
    )
    return base, replace(base, probe=Fraction(numerator, 1024))


def _anchors():
    return {
        'center': point((0, 0, 0)),
        **{
            f'{arm}_{n}': _axis_point(axis, Fraction(x, 8))
            for arm, axis in ARMS.items()
            for n, x in ((1, 3), (2, 5))
        },
    }


def _check_history(name, model, owners, key):
    if model.probe != Fraction(137, 1024):
        return
    pair = _read(CASE / 'terminal_trees_v1.json.gz', TREES)
    history = (
        pair[name]['history']
        if name == 'edited'
        else _read(CASE / 'span_history_v1.json.gz', ORIGINAL)
    )
    cut = history['cuts'][str(model.probe)]
    if (
        cut['result_key'] != key
        or cut['model_sha256'] != model.digest
        or owners['center'] != cut['center_component']
    ):
        raise ValueError('A registered tree branch changed identity')
    for label, owner in owners.items():
        if label != 'center' and {
            piece['hull_component'] for piece in cut['spans'][label]['pieces'].values()
        } != {owner}:
            raise ValueError('Anchor and fixed volume identify different branches')


def _span(model, base, axis, carriers, parents, source):
    box = _sleeve(axis, LOW, HIGH)
    whole, parts = free_volume_partition(model, carriers, section=box)
    weights = _launch(parts, parents, source)
    areas = [area_bounds(base, _plane(box, axis, d)) for d in (LOW, HIGH)]
    return weights, dict(
        volume_nm3=_bounds(whole.lower, whole.upper),
        area_nm2=[list(map(str, a)) for a in areas],
        area_preference=_preference(*(_Interval(*a) for a in areas)),
    )


@attributed('dfnd', route='benchlab')
def observe(name: str, numerator: int) -> dict:
    """Project separate branches and evaluate both start laws on the open mesh."""
    base, model = _model(name, numerator)
    small = native_data(base, backend='python')
    large = small.at_probe(
        puw.quantity(float(model.probe), 'nm'), backend='python', workers=1
    )
    row = _on_mesh(base, model, small, large)
    _check_history(name, model, row['owners'], row['result_key'])
    return dict(protocol_sha256=PROTOCOL, name=name, **row)


def _on_mesh(base, model, small, large):
    """Measure the same two preparations on a supplied pair of strict graphs."""
    graph = small.dfn.region_graph
    current = large.dfn.region_graph
    if graph is None or current is None:
        raise ValueError('Both levels require the strict DFN')
    (open_component,) = graph['components']
    edges, boundary = _crossing_kernel(graph, open_component)
    ocean: Counter = sum(boundary.values(), Counter())
    parents = {v: u for v, u in parent_pairs(small, large, backend='python')}
    owners = {key: _native_owner(large, p) for key, p in _anchors().items()}
    key = large.dfn.parameters['result_key']
    children = {c['id']: set(c['region_ids']) for c in current['components']}
    carriers = _carriers(current)
    arms: dict[str, dict] = {}
    for arm, axis in ARMS.items():
        ids = dict(
            center=owners['center'], first=owners[f'{arm}_1'], outer=owners[f'{arm}_2']
        )
        if None in ids.values() or len(set(ids.values())) != 3:
            arms[arm] = dict(status='missing_or_joined', preference='unresolved')
            continue
        footprints = {
            k: {parents[v] for v in children[owner]} for k, owner in ids.items()
        }
        weights, spatial = _span(
            model, base, axis, carriers, parents, children[ids['first']]
        )
        arms[arm] = dict(
            footprints={k: sorted(v) for k, v in footprints.items()},
            **spatial,
            **_walk(footprints, edges, ocean, weights),
        )
    return dict(
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        open_model_sha256=base.digest,
        open_result_key=small.dfn.parameters['result_key'],
        result_key=key,
        edges={i: dict(counts) for i, counts in edges.items()},
        ocean=dict(ocean),
        owners=owners,
        regions={
            n['id']: dict(
                parent=parents[n['id']],
                owner=n['component_id'],
                witness_nm=n['witness_nm'],
                atoms=carriers[n['id']],
            )
            for n in current['nodes']
        },
        arms=arms,
    )


def _partition_matches(native, reference, expected):
    return (
        None not in native
        and set(reference) == expected
        and len(set(zip(native, reference, strict=True)))
        == len(set(native))
        == len(expected)
    )


def _matches(a, b):
    lo, hi = map(Fraction, a)
    low, high = map(Fraction, b)
    return max(lo, low) <= min(hi, high)


def check_cut(name: str, numerator: int, row: dict) -> dict:
    """Check all regional witnesses, five anchor owners and both launch volumes."""
    base, model = _model(name, numerator)
    if (
        row['protocol_sha256'] != PROTOCOL
        or row['model_sha256'] != model.digest
        or row['open_model_sha256'] != base.digest
        or row['name'] != name
    ):
        raise ValueError('Unmatched branch record')
    anchors = _anchors()
    hull, context = _measure_with_context(model, anchors)
    positions = {
        str(i): point(list(map(Fraction, region['witness_nm'])))
        for i, region in row['regions'].items()
    }
    query = _clip_points(context, positions)
    reference = [hull['locations'][key]['region'] for key in anchors]
    native = [row['owners'][key] for key in anchors]
    for i, region in row['regions'].items():
        native.append(region['owner'])
        reference.append(query[str(i)]['region_id'])
    if not _partition_matches(native, reference, set(hull['incidence'])):
        raise ArithmeticError('Branch partition mismatch')
    volumes = {}
    for arm, axis in ARMS.items():
        span = row['arms'][arm]
        label = f'{arm}_1'
        box = _sleeve(axis, LOW, HIGH)
        clip = _measure(_clipped(model, box), {label: anchors[label]}, BUDGET)
        if (
            clip['regions'] != 1
            or not clip['locations'][label]['free']
            or Fraction(clip['volume_nm3'][0]) <= 0
        ):
            raise ArithmeticError(
                'The fixed launch box requires one positive component'
            )
        if span['status'] == 'measured':
            total = sum(
                (
                    _Interval(*map(Fraction, s['volume_nm3']))
                    for s in span['starts'].values()
                ),
                _exact(0),
            )
            if not _matches(clip['volume_nm3'], span['volume_nm3']) or not _matches(
                clip['volume_nm3'], (total.lower, total.upper)
            ):
                raise ArithmeticError(
                    'Starting weights do not conserve the independently checked volume'
                )
        volumes[arm] = clip
    return dict(
        hull=hull,
        large_region_owners={k: v['region_id'] for k, v in query.items()},
        clips=volumes,
        native_agrees=True,
    )


def _records():
    for name, counts in RADII.items():
        for n in counts:
            yield f'{name}_{n}', name, n


def predictions() -> dict:
    """Record the two arm comparisons at each registered probe and geometry."""
    return dict(
        schema='topomt.benchlab.branch-attachment/1',
        protocol_sha256=PROTOCOL,
        trees_sha256=TREES,
        cuts={key: observe(name, n) for key, name, n in _records()},
    )


def evaluate(path: Path) -> dict:
    """Compare the frozen observations with the independent model and target planes."""
    raw = path.read_bytes()
    data = json.loads(gzip.decompress(raw))
    if data['protocol_sha256'] != PROTOCOL or data['trees_sha256'] != TREES:
        raise ValueError(
            'The matched observations require their registered protocol and tree'
        )
    checks = {}
    for key, name, n in _records():
        print(key, flush=True)
        checks[key] = check_cut(name, n, data['cuts'][key])
    return _score(sha256(raw).hexdigest(), data, checks)


def _score(digest, data, checks):
    from devtools.benchlab.multiarm_chamber import _config

    expected = {key for key, _, _ in _records()}
    if (
        set(data['cuts']) != expected
        or set(checks) != expected
        or not all(row['native_agrees'] for row in checks.values())
    ):
        raise ValueError('Scoring requires the complete matched comparison')
    targets = _config()['window_locations_nm']
    scores = {}
    for arm in ARMS:
        outcomes = {v['arms'][arm]['preference'] for v in data['cuts'].values()}
        result = outcomes.pop() if len(outcomes) == 1 else 'unresolved'
        inside = HIGH <= Fraction(targets[arm])
        scores[arm] = dict(
            inside_chamber=inside,
            preference=result,
            correct=None if result == 'unresolved' else (result == 'inward') == inside,
        )
    return dict(
        schema='topomt.benchlab.branch-attachment.reference/1',
        predictions_sha256=digest,
        checks=checks,
        scores=scores,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reference', type=Path)
    args = parser.parse_args()
    _write(args.output, evaluate(args.reference) if args.reference else predictions())
