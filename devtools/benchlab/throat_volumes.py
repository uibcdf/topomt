"""Compare physical side volumes and whole-node cuts on two meshes of one throat."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from time import perf_counter

from devtools.benchlab import buried_split as split
from devtools.benchlab import buried_split_reference as ref
from devtools.benchlab import mouth_competition as parent
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_lineage import parent_pairs
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, _sum, native_data
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.two_chamber_tube import CASE
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify._interval import _exact, _Interval, _outward
from devtools.reference_validator.verify.geometry import contains
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _partition
from topomt.dfnd.mouth_profile import _crossing_kernel
from topomt.tools.features import FeatureExtentReference

PROTOCOL = '83a406d7e811e06a337384fdd2d6795e74d4dfcaa817bd02b9c976decdb25cef'
SEARCH = '6824fb40ca5bd727aa14f4d3df1dec7da04d5c903c4a1d304d1e5fb9c484876b'
PLANE = F(-1, 4)
SIDES = ('left', 'right')
STATES = ('start', 'lower', 'upper')
LIMIT = F(1, 10**9)


def sources() -> dict:
    """Bind the two selected probe series and the two abstentions."""
    if (
        sha256((CASE / 'throat_volumes_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Throat protocol changed')
    cfg = ref.spec()
    _read(CASE / 'buried_split_reference_v1.json.gz', split.REFERENCE)
    record = _read(CASE / 'buried_split_results_v1.json.gz', SEARCH)
    if (
        record['reference_sha256'] != split.REFERENCE
        or record['input_sha256'] != ref.INPUT
        or record['parent_results_sha256'] != cfg['parent_results_sha256']
    ):
        raise ValueError('Search provenance changed')
    selected = {}
    for name, row in record['cases'].items():
        pred = row['prediction']
        prior = split.original(name)
        split.compare_history(pred, prior)
        if pred['selected'] is None:
            continue
        if pred['selected'] != pred['bounds'][1]:
            raise ValueError('Expected selection at upper endpoint')
        selected[name] = dict(paired=row, original=prior)
    if set(selected) != {'throat_first', 'narrow_interval'}:
        raise ValueError('Unexpected split or abstention')
    return selected


def _interval(pair):
    return _Interval(*map(F, pair))


def _save(value):
    # Preserve strict inequalities even for slivers beside a closing mouth.
    v = _outward(value, 160)
    if (value.lower > 0 and v.lower == 0) or (value.upper < 0 and v.upper == 0):
        raise ArithmeticError('Storage precision lost a strict sign')
    if v.upper - v.lower > LIMIT:
        raise ArithmeticError('Insufficient volume precision')
    return [str(v.lower), str(v.upper)]


def common(*values: _Interval) -> _Interval:
    """Require simultaneous agreement of all bounds, including their widths."""
    for v in values:
        _save(v)
    lo = max(v.lower for v in values)
    hi = min(v.upper for v in values)
    if lo > hi:
        raise ArithmeticError('No common volume across measurements')
    return _Interval(lo, hi)


def side_volume(value: _Interval, *, occupied: bool) -> _Interval:
    """Accept a positive contribution or intersect with a geometric zero."""
    _save(value)
    if not occupied:
        if value.lower > 0 or value.upper < 0:
            raise ArithmeticError('Nonzero integral on an independently empty side')
        return _exact(0)
    if value.lower <= 0:
        raise ArithmeticError('Expected a resolved positive side contribution')
    return value


def _boxes(model):
    lo, hi = model.domain.lower, model.domain.upper
    return dict(
        left=Box(lo, point((PLANE, *hi[1:]))), right=Box(point((PLANE, *lo[1:])), hi)
    )


def _check_plane(model, closed):
    # The nearest of the four corners covers everything beyond a small
    # square. On the modified mesh this square is inside one carrier.
    radius = model.atoms[4].radius + model.probe
    if (
        radius**2 <= F(23**2 + 24**2, 64**2)
        or (radius**2 >= F(9, 32)) != closed
        or any((model.atoms[i].radius + model.probe) ** 2 >= F(9, 32) for i in (0, 12))
    ):
        raise ArithmeticError('Unexpected throat or terminal clearance')
    if len(model.atoms) == 20:
        tet = ref.central_cell(model)
        # Check an even larger square to ensure strict interior containment.
        if not all(
            contains(tet, point((PLANE, y, z)))
            for y, z in product((-F(1, 32), F(1, 32)), repeat=2)
        ):
            raise ArithmeticError('Free plane may extend beyond the buried carrier')


def _reference(model, graph, closed):
    _check_plane(model, closed)
    anchors = {
        **ref.anchors(),
        'left': point((F(-3, 4), 0, 0)),
        'right': point((F(3, 4), 0, 0)),
        'throat': point((PLANE, 0, 0)),
    }
    nodes = {f'node_{v["id"]}': v['component_id'] for v in graph['nodes']}
    hull = [p for p in graph['patches'] if p['on_hull']]
    for tag, rows in [('patch', hull), ('node', graph['nodes'])]:
        for row in rows:
            anchors[f'{tag}_{row["id"]}'] = point(list(map(F, row['witness_nm'])))
    budget = VolumeRequest(absolute_nm3=LIMIT)
    proof = _measure(model, anchors, budget)
    native = dict(
        region_owners=nodes,
        hull_patches=[f'patch_{p["id"]}' for p in hull],
        openings=graph['openings'],
    )
    ends = split.verify_terminal_owners(dict(native=native, proof=proof))
    loc = proof['locations']
    if (
        proof['regions'] != 1 + closed
        or set(ends.values()) != set(SIDES)
        or loc['throat']['free'] == closed
    ):
        raise ArithmeticError('Unexpected hull or throat topology')
    proofs = {'whole': proof}
    for side, anchor in zip(SIDES, ('west', 'east'), strict=True):
        if not loc[anchor]['free'] or loc[anchor]['region'] != loc[side]['region']:
            raise ArithmeticError('Axial point lost its exit')
        clipped = replace(model, domain=_boxes(model)[side])
        row = _measure(
            clipped, {k: anchors[k] for k in (side, anchor, 'throat')}, budget
        )
        places = row['locations']
        if (
            row['regions'] != 1
            or row['openings'] != 2 - closed
            or not places[anchor]['free']
            or places[side]['opening'] is None
            or places['throat']['free'] == closed
            or (
                not closed
                and places['throat']['opening'] in (None, places[side]['opening'])
            )
        ):
            raise ArithmeticError('Physical exit and artificial section do not match')
        proofs[side] = row
    return proofs, ends


def _sides(model, graph, closed):
    # The plane is covered outside the central carrier. Continuity confines
    # every other connected node to one side, even for straddling tetrahedra.
    xs = {a.source_id: a.center[0] for a in model.atoms}
    ownership = {}
    crossing = []
    for cell in graph['cells']:
        ids = cell['region_ids']
        if not ids:
            continue
        atoms = cell['atom_indices']
        left, right = min(xs[i] for i in atoms), max(xs[i] for i in atoms)
        if len(xs) == 16 and left < PLANE < right:
            raise ValueError('Parent mesh does not respect the section')
        if sorted(atoms) == [16, 17, 18, 19]:
            if len(ids) != 1 + closed:
                raise ArithmeticError('Unexpected central split')
            if not closed:
                crossing.extend(ids)
        for i in ids:
            if i in crossing:
                ownership[i] = set(SIDES)
            elif right <= PLANE or left >= PLANE:
                ownership[i] = {'left' if right <= PLANE else 'right'}
            else:
                x = F(graph['nodes'][i]['witness_nm'][0])
                if x == PLANE:
                    raise ArithmeticError('Unexpected free point on the plane')
                ownership[i] = {'left' if x < PLANE else 'right'}
    if len(crossing) != int(len(xs) == 20 and not closed):
        raise ArithmeticError('Missing central carrier')
    return ownership, crossing


def check_terminals(groups: dict, terminals: dict) -> None:
    """Reject any displaced or missing original mouth."""
    if set(terminals) != set(SIDES) or any(
        not terminals[k] or not terminals[k] <= groups[k] for k in SIDES
    ):
        raise ValueError('Incorrect terminal assignment')


def score(left: dict, right: dict, selected: list[int], key: str) -> dict:
    """Evaluate the complete left selection against the supplied plane."""
    parts = {i: (_save(left[i]), _save(right[i])) for i in left}
    result = FeatureExtentReference(
        parts, unit='nm**3', support_key=key, reference_key='four-ring:x<=-1/4 nm'
    ).compare(selected, support_key=key)
    fields = ('minimum_union_error', 'symmetric_difference', 'missed', 'excess')
    data = {k: list(map(str, result[k])) for k in fields}
    gap = _interval(data['symmetric_difference']) - _interval(
        data['minimum_union_error']
    )
    return dict(
        left=sorted(selected), above_minimum=_save(gap.clip(F(), gap.upper)), **data
    )


def _cuts(graph, ends, parts, crossing, key):
    adj, terminals = {}, {}
    for comp in graph['components']:
        edges, exits = _crossing_kernel(graph, comp)
        adj.update(edges)
        terminals.update({ends[k]: sorted(v) for k, v in exits.items()})
    rows = []
    fixed = {
        side: {i for i, v in parts[side].items() if v.lower > 0 and i not in crossing}
        for side in SIDES
    }
    for choice in SIDES if crossing else (None,):
        groups = {
            side: ids.union(crossing if side == choice else [])
            for side, ids in fixed.items()
        }
        check_terminals(groups, {k: set(v) for k, v in terminals.items()})
        row = score(parts['left'], parts['right'], sorted(groups['left']), key)
        row['connected'] = {k: len(_partition(adj, v)) == 1 for k, v in groups.items()}
        row['central_choice'] = choice
        rows.append(row)
    return rows, terminals


def _state(model, data, closed):
    _check_model(data, model)
    graph = data.dfn.region_graph
    key = data.dfn.parameters['result_key']
    start = perf_counter()
    proofs, ends = _reference(model, graph, closed)
    middle = perf_counter()
    owners, crossing = _sides(model, graph, closed)
    parts, totals = {}, {}
    for k, domain in {'whole': None, **_boxes(model)}.items():
        total, nodes = regional_volumes(model, graph, domain)
        if nodes.keys() != owners.keys():
            raise ValueError('Missing regional volumes')
        parts[k] = {
            i: side_volume(v, occupied=k == 'whole' or k in owners[i])
            for i, v in nodes.items()
        }
        totals[k] = _save(total)
    for i, v in parts['whole'].items():
        common(v, parts['left'][i] + parts['right'][i])
    cuts, terminals = _cuts(graph, ends, parts, crossing, key)
    print(
        f'  reference {middle - start:.3f}s, allocation {perf_counter() - middle:.3f}s',
        flush=True,
    )
    return dict(
        key=key,
        model_sha256=model.digest,
        reference=proofs,
        terminals=terminals,
        nodes_nm3={
            k: {str(i): _save(v) for i, v in row.items()} for k, row in parts.items()
        },
        totals_nm3=totals,
        crossing=crossing,
        selections=cuts,
        carriers={
            str(i): c['atom_indices'] for c in graph['cells'] for i in c['region_ids']
        },
    )


def _lineage(data, states, archive):
    base, lower, upper = [data[k] for k in STATES]

    def pairs(a, b):
        return {
            child: parent_id
            for child, parent_id in parent_pairs(a, b, backend='python')
        }

    first, last = pairs(base, lower), pairs(lower, upper)
    direct = pairs(base, upper)
    if direct != {i: first[j] for i, j in last.items()}:
        raise ArithmeticError('Inconsistent lineage through lower probe')
    losses: dict[str, dict] = {}
    for a, b, mapping in [
        ('start', 'lower', first),
        ('lower', 'upper', last),
        ('start', 'upper', direct),
    ]:
        losses[b + '_from_' + a] = {}
        for k in ('whole', *SIDES):
            small = states[a]['nodes_nm3'][k]
            large = states[b]['nodes_nm3'][k]
            for i, volume in small.items():
                loss = _interval(volume) - _sum(
                    _interval(large[str(j)]) for j, p in mapping.items() if p == int(i)
                )
                if loss.upper < 0:
                    raise ArithmeticError(
                        'A descendant gained volume at a larger probe'
                    )
            losses[b + '_from_' + a][k] = _save(
                _interval(states[a]['totals_nm3'][k])
                - _interval(states[b]['totals_nm3'][k])
            )
    if archive is not None:
        if direct != dict(archive['transfer']['pairs']) or direct != dict(
            archive['via_lower']
        ):
            raise ArithmeticError('Changed parent identities')
        for state in STATES:
            row = states[state]
            for label, side in zip(('west', 'east'), SIDES, strict=True):
                i = archive['checks'][state]['anchors'][label]
                if (
                    row['carriers'][str(i)] != [16, 17, 18, 19]
                    or _interval(row['nodes_nm3'][side][str(i)]).lower <= 0
                ):
                    raise ArithmeticError('Axial child has no volume on its side')
        for i, side in archive['child_ends'].items():
            if _interval(states['upper']['nodes_nm3'][side][i]).lower <= 0:
                raise ArithmeticError('Child lost its original exit')
    return dict(
        direct=sorted([i, j] for i, j in direct.items()),
        lower_to_start=sorted([i, j] for i, j in first.items()),
        upper_to_lower=sorted([i, j] for i, j in last.items()),
        losses_nm3=losses,
    )


def _mesh(model, source, probes):
    changed = len(model.atoms) == 20
    prior = source['original']
    samples = (
        source['paired']['prediction']['samples']
        if changed
        else prior['initial']['samples'] + prior['refined']['samples']
    )
    keys = {s['probe_nm']: s['result_key'] for s in samples}
    data = {}
    states = {}
    base = native_data(model, backend='python')
    for k, r in probes.items():
        data[k] = (
            base
            if k == 'start'
            else base.at_probe(puw.quantity(r, 'nm'), backend='python', workers=1)
        )
        if data[k].dfn.parameters['result_key'] != keys[r]:
            raise ValueError('Rebuilt graph differs from archived search')
        print(len(model.atoms), k, r, flush=True)
        states[k] = _state(replace(model, probe=F(r)), data[k], k == 'upper')
    result = dict(states=states)
    if len(data) == 3:
        result['lineage'] = _lineage(
            data, states, source['paired'] if changed else None
        )
    return result


def reconcile(rows: list[dict]) -> dict:
    """Compare original node sums, box integrals and independent enclosures."""
    readings: dict[str, list[_Interval]] = {k: [] for k in ('whole', *SIDES)}
    for row in rows:
        totals = {k: _interval(v) for k, v in row['totals_nm3'].items()}
        parts = row['nodes_nm3']
        for i, v in parts['whole'].items():
            common(
                _interval(v), _interval(parts['left'][i]) + _interval(parts['right'][i])
            )
        for k in readings:
            readings[k].extend(
                [
                    totals[k],
                    _sum(_interval(v) for v in parts[k].values()),
                    _interval(row['reference'][k]['volume_nm3']),
                ]
            )
        readings['whole'].append(totals['left'] + totals['right'])
        whole = row['reference']['whole']
        if whole['regions'] == 2:
            for side in SIDES:
                label = whole['locations'][side]['region']
                (region,) = [r for r in whole['components'] if r['id'] == label]
                readings[side].append(_interval(region['volume_nm3']))
    values = {k: common(*vs) for k, vs in readings.items()}
    common(values['whole'], values['left'] + values['right'])
    return dict(
        volumes_nm3={k: _save(v) for k, v in values.items()},
        weights={k: _save(values[k] / values['whole']) for k in SIDES},
    )


@attributed('dfnd', route='benchlab')
def pair(name: str, source: dict, *, only_start: bool = False) -> dict:
    """Compare the original and buried-site meshes at identical frozen probes."""
    original = parent.fixture(name)
    modified = ref.fixture(name)
    ref.central_cell(modified)
    if (
        original.atoms != modified.atoms[:16]
        or original.domain != modified.domain
        or original.probe != modified.probe
    ):
        raise ValueError('The two steric models differ')
    pred = source['paired']['prediction']
    probes = dict(
        zip(STATES, [pred['samples'][0]['probe_nm'], *pred['bounds']], strict=True)
    )
    if only_start:
        probes = {'start': probes['start']}
    meshes = {str(len(m.atoms)): _mesh(m, source, probes) for m in (original, modified)}
    return dict(
        probes_nm=probes,
        meshes=meshes,
        agreement={
            k: reconcile([mesh['states'][k] for mesh in meshes.values()])
            for k in probes
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    inputs = sources()
    cases = {
        name: pair(name, inputs[name]) for name in ('narrow_interval', 'throat_first')
    }
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.throat-volumes/1',
            protocol_sha256=PROTOCOL,
            search_sha256=SEARCH,
            plane_nm=str(PLANE),
            cases=cases,
        ),
    )
