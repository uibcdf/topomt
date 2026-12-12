"""Compare first section crossings and eventual footprint hits on the same walks."""

import argparse
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import branch_areas as area
from devtools.benchlab import branch_attachment as branch
from devtools.benchlab import branch_mesh_check as check
from devtools.benchlab import branch_support as support
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multiarm_chamber import CASE
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.reference_validator.verify._interval import _Interval
from topomt._ackredit import attributed
from topomt.dfnd._component_graph import _partition

PROTOCOL = '33d524e062a8a97d9ca730f42148933a342a77422db3793b389e2cfa81e52c8f'
SUPPORT = '0d1fa624759688cae8ae54fc6a9e4c8b800689ab3a82292fece6849ebd249346'
AREAS = 'ba0d8f78b034571a7f02efc0763f3c846adaba4f33d0244720c8ab8dca9152c5'


def _unit(value):
    return value.clip(Fraction(0), Fraction(1))


def _exits(edges, ocean, near, far, center, outer):
    if (
        near & far
        or not (near | far) <= edges.keys()
        or not center <= near
        or not outer <= far
    ):
        raise ValueError('Disjoint sides must contain their projected targets')
    band = edges.keys() - near - far
    if len(_partition(edges, band)) != 1:
        raise ValueError('Require a connected first span')
    if set(ocean) & band:
        raise ValueError('Direct hull exit from the first span')
    if any(far.intersection(edges[v]) for v in near):
        raise ValueError('A bypass connects opposite sides')
    outside = {u for v in band for u in edges[v] if u not in band}
    if not (outside & near and outside & far):
        raise ValueError('Both sections must be open')
    return band, outside


def coupled(
    edges: dict, ocean: dict, near: set, far: set, center: set, outer: set
) -> dict:
    """Bound first-plane and later target outcomes for every node in the band.

    Resolve the first step out of the band by its landing node. The rest
    of a Markov walk depends only on that node. Grouping parallel passages
    is valid because all passages to a given landing node cross the same
    plane. Preserve the possibility of a return or later hull escape.
    """
    band, landings = _exits(edges, ocean, near, far, center, outer)
    destinations = branch.OUTCOMES
    projected = area.checked_bounds(edges, ocean, center, outer)
    projected.update(dict.fromkeys(center, (area.ONE, area.ZERO, area.ZERO)))
    projected.update(dict.fromkeys(outer, (area.ZERO, area.ONE, area.ZERO)))
    fixed = area.checked_bounds(edges, ocean, near, far)
    # Making all exterior nodes absorbing keeps the interior kernel intact.
    arrival = {
        u: area.checked_bounds(edges, ocean, {u}, (near | far) - {u})
        for u in sorted(landings)
    }
    records = {}
    for v in sorted(band):
        row = dict(zip(destinations, projected[v], strict=True))
        if fixed[v][2] != area.ZERO:
            raise ArithmeticError('Unexpected escape before a section')
        for i, (side, nodes) in enumerate((('near', near), ('far', far))):
            row[side] = fixed[v][i]
            for j, target in enumerate(destinations):
                row[side + '_' + target] = _unit(
                    _sum(arrival[u][v][0] * projected[u][j] for u in landings & nodes)
                )
            if not agree(_sum(row[side + '_' + k] for k in destinations), row[side]):
                raise ArithmeticError('First section marginal changed')
        if any(
            not agree(row['near_' + k] + row['far_' + k], row[k]) for k in destinations
        ):
            raise ArithmeticError('Projected target marginal changed')
        if not agree(_sum(arrival[u][v][0] for u in landings), area.ONE):
            raise ArithmeticError('First landing probabilities do not sum to one')
        records[v] = row
    return records


def summarize(fields: dict, weights: dict) -> dict:
    """Average the paired outcomes over one declared launch preparation."""
    if (
        not weights
        or not weights.keys() <= fields.keys()
        or any(x.lower <= 0 for x in weights.values())
    ):
        raise ValueError('Every launch needs positive mass inside the band')
    mass = _sum(weights.values())
    values = {
        k: _unit(_sum(w * fields[v][k] for v, w in weights.items()) / mass)
        for k in next(iter(fields.values()))
    }
    return dict(
        preference=branch._preference(values['near'], values['far']),
        **{k: support._record(x) for k, x in values.items()},
    )


def sides(cells: list, positions: dict | list) -> tuple[set, set, set]:
    """Require a conforming band on the registered arm, without cutting any wet node."""
    near, band, far = set(), set(), set()
    seen: set[int] = set()
    for cell in cells:
        ids = cell['region_ids']
        if not ids:
            continue
        if len(set(ids)) != len(ids) or seen.intersection(ids):
            raise ValueError('A wet region cannot be repeated')
        seen.update(ids)
        coords = [positions[i] for i in cell['atom_indices']]
        low, high = min(coords), max(coords)
        if high <= branch.LOW:
            near.update(ids)
        elif low >= branch.HIGH:
            far.update(ids)
        elif branch.LOW <= low < high <= branch.HIGH:
            band.update(ids)
        else:
            raise ValueError('Wet cells must not straddle a fixed plane')
    return near, band, far


def _interval(pair):
    return _Interval(*map(Fraction, pair))


def _verify(fields, averages, original, starts):
    for key in ('uniform', 'volume'):
        if any(
            not branch._matches(averages[key][k], original[key][k])
            for k in branch.OUTCOMES
        ):
            raise ArithmeticError('Projected average differs from frozen walk')
    for i, values in starts.items():
        if any(
            not agree(fields[int(i)][k], p)
            for k, p in zip(branch.OUTCOMES, values, strict=True)
        ):
            raise ArithmeticError('Projected node differs from frozen walk')


def _profile(axis, model, graph, kernels, arm, weighted, volumes, reference):
    positions = {a.source_id: a.center[axis] for a in model.atoms}
    near, band, far = sides(graph['cells'], positions)
    center, outer = (set(arm['footprints'][k]) for k in ('center', 'outer'))
    opened = {int(i): _interval(pair) for i, pair in volumes.items()}
    selected = {int(i): _interval(s['volume_nm3']) for i, s in arm['starts'].items()}
    if (
        not agree(_sum(opened.values()), _interval(reference))
        or not opened.keys() <= band
    ):
        raise ArithmeticError('Open preparation differs from fixed box')
    laws = dict(uniform=dict.fromkeys(selected, area.ONE), volume=selected, open=opened)
    result: dict = dict(band=sorted(band))
    for rule, (edges, ocean) in kernels.items():
        if near | band | far != edges.keys():
            raise ValueError('Unassigned wet regions')
        fields = coupled(edges, ocean, near, far, center, outer)
        averages = {key: summarize(fields, w) for key, w in laws.items()}
        if rule == 'count':
            starts = {
                i: [_Interval(Fraction(p), Fraction(p)) for p in s['hits']]
                for i, s in arm['starts'].items()
            }
            _verify(fields, averages, arm, starts)
        else:
            starts = {i: list(map(_interval, s)) for i, s in weighted['starts'].items()}
            _verify(fields, averages, weighted, starts)
        exits = [
            _sum(w for v in band for u, w in edges[v].items() if u in group)
            for group in (near, far)
        ]
        if rule == 'area':
            for j, side in enumerate(('b', 'a')):
                lo, hi = map(Fraction, arm['area_nm2'][j])
                value = exits[j]
                if (
                    not lo <= value.lower <= value.upper <= hi
                    or support._record(value) != weighted['cuts_nm2'][side]
                ):
                    raise ArithmeticError(
                        'The section differs from its independent bounds or earlier cut'
                    )
        result[rule] = dict(
            section_weights=list(map(support._record, exits)),
            mixed_near=support._record(exits[0] / _sum(exits)),
            nodes={
                v: {k: support._record(x) for k, x in row.items()}
                for v, row in fields.items()
            },
            averages=averages,
        )
    return result


@attributed('dfnd', route='benchlab')
def measure(name: str, volumes: dict, areas: dict) -> dict:
    """Replay the strict DFN, integrate the actual passages and compare both arms."""
    model, graph, walk = support.receive(name)
    check.verify_launch(walk, check.parent_check())
    source = volumes['cases'][name]
    weights = areas['cases'][name]
    if not source['key'] == weights['key'] == walk['open_result_key']:
        raise ValueError('Incompatible open graph')
    patches, seams = area.inventory(model, graph)

    def recorded(kind, integrals):
        saved = weights[kind + '_nm2']
        if {str(i): support._record(v) for i, v in integrals.items()} != saved:
            raise ArithmeticError('Crossing identity or free area changed')
        return {int(i): _interval(pair) for i, pair in saved.items()}

    kernels = dict(
        count=area.network(
            graph, dict.fromkeys(patches, area.ONE), dict.fromkeys(seams, area.ONE)
        ),
        area=area.network(
            graph, recorded('patches', patches), recorded('seams', seams)
        ),
    )
    arms = {}
    for axis, arm in enumerate(('east', 'north')):
        box = arm + '_1'
        arms[arm] = _profile(
            axis,
            model,
            graph,
            kernels,
            walk['arms'][arm],
            weights['arms'][arm],
            source['sections_nm3'][box],
            volumes['boxes'][box]['volume_nm3'],
        )
    return dict(key=source['key'], arms=arms)


def run() -> dict:
    """Enforce the registered inputs before applying either stopping rule."""
    volumes = _read(CASE / 'branch_support_v1.json.gz', SUPPORT)
    areas = _read(CASE / 'branch_areas_v1.json.gz', AREAS)
    if sha256(
        (CASE / 'fixed_sections_protocol.md').read_bytes()
    ).hexdigest() != PROTOCOL or any(
        data['results_sha256'] != check.RESULTS
        or data['protocol_sha256'] != support.PROTOCOL
        for data in (areas, volumes)
    ):
        raise ValueError('Changed section protocol or mesh archive')
    return dict(
        schema='topomt.benchlab.fixed-sections/1',
        protocol_sha256=PROTOCOL,
        support_sha256=SUPPORT,
        areas_sha256=AREAS,
        results_sha256=check.RESULTS,
        cases={
            name: measure(name, volumes, areas) for name in check.results()['cases']
        },
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, run())
