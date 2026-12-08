"""Project equilibrium volumes and source-dependent visits on the frozen Y graph."""

import argparse
import json
from collections import defaultdict
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from math import fsum, log
from pathlib import Path

from devtools.benchlab.junction_profiles import free_volume_partition
from devtools.benchlab.junction_reference import Y, input_profile
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify._interval import _exact, _Interval, _outward
from devtools.reference_validator.verify.geometry import contains, point_is_free

MOUTHS = ('east', 'north', 'west')
STUDY = CASE / 'junction_profiles_v1'
WALK = CASE / 'junction_walk_v1/first_exit_results.json'
WALK_SHA = '6a8efae6e53f71c8629f61ec6b43a8a77ac3d6cf5dc87174d5ad80c741d95307'


def _bound(numerator, denominator, lower):
    if not numerator and not denominator:
        return '-Infinity' if lower else 'Infinity'
    if not denominator:
        return 'Infinity'
    if not numerator:
        return '-Infinity'
    ratio = numerator / denominator
    if ratio == 1:
        return '0'
    with localcontext() as ctx:
        ctx.prec = 24
        ctx.rounding = ROUND_FLOOR if lower else ROUND_CEILING
        value = (Decimal(ratio.numerator) / Decimal(ratio.denominator)).ln()
        return str(value.next_minus() if lower else value.next_plus())


def log_volume_ratio(reference: _Interval, target: _Interval) -> list:
    """Bound ln(reference/target), allowing zero or unresolved support."""
    if min(reference.lower, target.lower) < 0:
        raise ValueError('Volume must be nonnegative')
    if reference.upper == target.upper == 0:
        return [None, None]
    return [
        _bound(reference.lower, target.upper, True),
        _bound(reference.upper, target.lower, False),
    ]


def _span(v):
    return [str(1000 * v.lower), str(1000 * v.upper)]


def _read(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f'Unexpected source digest for {path.name}')
    return json.loads(raw)['cases'][Y]


def _inputs():
    case, walks = _read(SOURCE, SOURCE_SHA), _read(WALK, WALK_SHA)
    model, _ = input_profile(Y)
    if model.digest != case['model_sha256'] or model.digest != walks['model_sha256']:
        raise ValueError('Distances, first exits and volumes must use the same model')
    (comp,) = case['graph']['components']
    walk = walks['components'][str(comp['component_id'])]
    rows = case['graph']['regions']
    ids = walk['fine']['ids']
    if (
        len(rows) != len(set(ids))
        or {n['id'] for n in rows} != set(ids)
        or len({n['tetrahedron_id'] for n in rows}) != len(rows)
    ):
        raise ValueError('Expected one measured free region per wet carrier')
    carriers = {n['id']: tuple(n['atom_indices']) for n in rows}
    atoms = {a.source_id: a.center for a in model.atoms}
    for n in rows:
        witness = point([Fraction(x) for x in n['witness_nm']])
        tet = Tetrahedron(tuple(atoms[i] for i in carriers[n['id']]))
        if not contains(tet, witness) or not point_is_free(model, witness):
            raise ValueError('Saved free witness differs from its all-atom carrier')
    return model, carriers, comp, walk, walks['input_attribution']


def _visits(walk, names):
    return {
        source: dict(zip(walk['ids'], walk['visits'][key], strict=True))
        for source, key in [('all', 'all'), *((m, str(names[m])) for m in MOUTHS)]
    }


def _project(depth, free, visits):
    layers = defaultdict(list)
    for v, k in depth.items():
        layers[k].append(v)
    weights = {
        k: sum((free[v] for v in group), _exact(0)) for k, group in layers.items()
    }
    fractions = {
        k: {s: fsum(vs[v] for v in group) for s, vs in visits.items()}
        for k, group in layers.items()
    }
    if any(abs(fsum(row[s] for row in fractions.values()) - 1) > 1e-10 for s in visits):
        raise ValueError('A projection must partition every measured visit fraction')
    result = []
    for k in sorted(layers):
        logs = {
            s: log(fractions[0][s] / f) if min(fractions[0][s], f) > 0 else None
            for s, f in fractions[k].items()
        }
        result.append(
            dict(
                depth=k,
                members=len(layers[k]),
                volume_A3=_span(weights[k]),
                delta_F_kBT=log_volume_ratio(weights[0], weights[k])
                if k
                else ['0', '0'],
                visit_fraction=fractions[k],
                negative_log_visit_ratio=logs,
            )
        )
    return result


def _profiles(comp, walk, free):
    names = walk['evaluation']['opening_names']
    columns = [walk['openings'].index(names[m]) for m in MOUTHS]
    fine, macro = walk['fine'], walk['macro']
    distances = {m: {} for m in MOUTHS}
    nearest, regions, q = {}, [], {}
    for i, v in enumerate(fine['ids']):
        d = [comp['per_opening'][str(names[m])]['depth'][str(v)] for m in MOUTHS]
        nearest[v] = min(d)
        if nearest[v] != comp['nearest_depth'][str(v)]:
            raise ValueError('Nearest layer differs from the per-opening distances')
        for m, hops in zip(MOUTHS, d, strict=True):
            distances[m][v] = hops
        q[v] = [fine['q'][i][j] for j in columns]
        regions.append(dict(id=v, hops=d, first_exit=q[v], volume_A3=_span(free[v])))

    macro_free, macro_depth, groups = {}, {}, []
    if sorted(v for members in walk['groups'] for v in members) != sorted(free):
        raise ValueError('Depth groups must partition the original regions')
    for i, (v, members) in enumerate(zip(macro['ids'], walk['groups'], strict=True)):
        if v != members[0] or len({nearest[x] for x in members}) != 1:
            raise ValueError('Incompatible depth group')
        macro_depth[v] = nearest[v]
        macro_free[v] = sum((free[x] for x in members), _exact(0))
        groups.append(
            dict(
                id=v,
                members=members,
                nearest_depth=nearest[v],
                volume_A3=_span(macro_free[v]),
                member_hop_ranges=[
                    [min(ds[x] for x in members), max(ds[x] for x in members)]
                    for ds in distances.values()
                ],
                member_first_exit_ranges=[
                    [min(q[x][j] for x in members), max(q[x][j] for x in members)]
                    for j in range(len(MOUTHS))
                ],
                first_exit=[macro['q'][i][j] for j in columns],
            )
        )
    visits = _visits(fine, names)
    projections = {
        m: _project(ds, free, visits)
        for m, ds in dict(nearest=nearest, **distances).items()
    }
    coarse = _project(macro_depth, macro_free, _visits(macro, names))
    for a, b in zip(projections['nearest'], coarse, strict=True):
        if (
            a['volume_A3'] != b['volume_A3']
            or abs(a['visit_fraction']['all'] - b['visit_fraction']['all']) > 1e-10
        ):
            raise ValueError('Depth grouping failed to conserve a layer weight')
    comparison = dict(
        reference=20,
        target=50,
        delta_F_kBT=log_volume_ratio(free[20], free[50]),
        negative_log_visit_ratio={s: log(vs[20] / vs[50]) for s, vs in visits.items()},
    )
    return dict(
        regions=regions,
        groups=groups,
        fine_depth_profiles=projections,
        grouped_nearest_profile=coarse,
        region_comparison=comparison,
    )


def _reported_volumes(whole, free):
    # Exact clipping can leave unrelated rational denominators in thousands
    # of digits. Enclose each integral once, before reporting any sum.
    whole = _outward(whole, 128)
    free = {r: _outward(v, 128) for r, v in free.items()}
    total = sum(free.values(), _exact(0))
    if max(total.lower, whole.lower) > min(total.upper, whole.upper) or max(
        total.upper, whole.upper
    ) - min(total.lower, whole.lower) > Fraction(1, 10**9):
        raise ValueError('Retained volume bounds exceed the whole-hull budget')
    if any(v.lower <= 0 for v in free.values()):
        raise ValueError('Every wet node in this Y requires a positive volume bound')
    return whole, free


def _result(model, comp, walk, attribution, whole, free):
    whole, free = _reported_volumes(whole, free)
    return dict(
        schema='topomt.benchlab.y-depth-profiles/1',
        model_sha256=model.digest,
        source_sha256=SOURCE_SHA,
        walk_sha256=WALK_SHA,
        protocol_sha256=sha256((STUDY / 'protocol.md').read_bytes()).hexdigest(),
        input_attribution=attribution,
        probe_A=2.4,
        mouth_order=list(MOUTHS),
        reported_dyadic_bits_nm3=128,
        whole_volume_A3=_span(whole),
        summed_region_volume_A3=_span(sum(free.values(), _exact(0))),
        **_profiles(comp, walk, free),
    )


def replay() -> dict:
    """Recompute the full-hull integral, local weights and four graph projections."""
    model, carriers, comp, walk, attribution = _inputs()
    whole, free = free_volume_partition(model, carriers)
    return _result(model, comp, walk, attribution, whole, free)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(replay(), sort_keys=True, indent=1, allow_nan=False) + '\n'
    )
