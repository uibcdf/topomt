"""Evaluate graph-inferred junction bands against independent atomic landmarks."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from math import sqrt
from pathlib import Path
from typing import Literal

from devtools.benchlab.atomic_junction_reference import DIGESTS, LAB, atomic_fixture
from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_graph import _incidence
from devtools.benchlab.junction_reference import Y, input_profile
from devtools.benchlab.junction_walk_study import SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.probe_radius_tree import _opening_id
from topomt import get_attribution
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor

REF_SHA = {
    'four_arm_crossing': 'b48341aec8edd64c9a021b0624117991bbb28ff13ebe064c0b70c99a30e5d50d',
    'paired_channel_junctions': 'cc18eab6272bc24c3f1998a1eedc2dd0e06ea3e0f49ac9cfdf2e651950c86a54',
}
PROTOCOL = LAB / 'four_arm_crossing/protocol.md'


def _evaluate(result, nodes, atoms, centers, names, distals, half_width):
    views = {'cores': dict(zones=result['cores'], terminal_arms=[], residual=[])}
    if result['initial'] is not None:
        views['initial'] = result['initial']
        views.update(result['thinned'])
    evaluation = {}
    for view, cut in views.items():
        zones = []
        for idx, zone in enumerate(cut['zones']):
            assigned = (
                sorted(names.get(m, str(m)) for m in cut['terminal_arms'][idx])
                if cut['terminal_arms']
                else None
            )
            corners = {a for v in zone for a in nodes[v]['atom_indices']}
            witnesses = [tuple(map(Fraction, nodes[v]['witness_nm'])) for v in zone]
            comparisons = []
            for c in centers:
                center = tuple(map(Fraction, c['point_nm']))

                def deviations(p):
                    return [abs(x - y) for x, y in zip(p, center)]

                lower = max(max(deviations(w)) for w in witnesses)
                upper = max(max(deviations(atoms[a])) for a in corners)
                farthest2 = max(sum(t * t for t in deviations(w)) for w in witnesses)
                comparisons.append(
                    dict(
                        reference=c['name'],
                        matches_terminal_arms=assigned == c['mouths'],
                        reference_region_ids=sorted(set(zone) & set(c['region_ids'])),
                        witness_half_width_A=float(10 * lower),
                        carrier_half_width_A=float(10 * upper),
                        farthest_witness_A=10 * sqrt(float(farthest2)),
                        witnesses_inside_reference_box=lower <= half_width,
                        carriers_inside_reference_box=upper <= half_width,
                    )
                )
            zones.append(
                dict(
                    region_count=len(zone),
                    assigned_mouths=assigned,
                    comparison=comparisons,
                )
            )
        distal_arms = {}
        if cut['residual']:
            for name, (m, ids) in distals.items():
                distal_arms[name] = bool(ids) and any(
                    g['mouths'] == [m] and set(ids) <= set(g['regions'])
                    for g in cut['residual']
                )
        evaluation[view] = dict(zones=zones, distal_in_own_arm=distal_arms)
    return evaluation


def observe(case: str, *, backend: Literal['python', 'rust'] = 'python') -> dict:
    """Infer bands from terminal incidences and evaluate geometry only afterwards."""
    if case == Y:
        original = _source(SOURCE, SOURCE_SHA)['cases'][Y]
        g = original['graph']
        comp = next(c for c in g['components'] if len(c['opening_ids']) == 3)
        adj, mouths = _graph(*_crossings(g, comp))
        result = extent(adj, mouths)
        model, _ = input_profile(Y)
        known = original['evaluation']
        names = {v['opening_id']: n for n, v in known['opening_witnesses'].items()}
        centers = [
            dict(name='origin', mouths=sorted(names.values()), **known['held_out'])
        ]
        distals = {
            n: (known['opening_witnesses'][n]['opening_id'], v['distal']['region_ids'])
            for n, v in known['arms'].items()
        }
        nodes = {v['id']: v for v in g['regions']}
        geometry = _evaluate(
            result,
            nodes,
            {a.source_id: a.center for a in model.atoms},
            centers,
            names,
            distals,
            Fraction(4, 10),
        )
        return dict(
            case=case,
            model_sha256=model.digest,
            graph_sha256=SOURCE_SHA,
            protocol_sha256=sha256(PROTOCOL.read_bytes()).hexdigest(),
            probe_nm=float(model.probe),
            reference_box_half_width_A=4,
            witness_tolerance_A=2.5,
            region_count=len(adj),
            mouths=names,
            evaluation=geometry,
            inference=result,
        )

    model, cfg, _ = atomic_fixture(case)
    data = native_data(model, backend=backend)
    g = data.dfn.region_graph
    if g is None:
        raise ValueError('Missing strict graph')
    comps = []
    for c in g['components']:
        adj, inc, mouths = _incidence(g, c)
        comps.append(
            dict(
                id=c['id'],
                region_ids=sorted(adj),
                edges=list(inc.values()),
                mouths={m: sorted(s) for m, s in mouths.items()},
                inference=extent(adj, mouths) if len(mouths) >= 3 else None,
            )
        )
    # Reserve input mouth names, true junction locations and witness coordinates
    # for evaluation after every finite component has been processed.
    ref = _source(LAB / case / 'reference_v1.json', REF_SHA[case])
    scale = cfg['spacing_nm']

    def locate(site):
        x = locate_anchor(
            data, puw.quantity([scale * v for v in site], 'nm'), backend=backend
        )
        return dict(
            point_nm=x['anchor_nm'],
            region_ids=x['region_ids'],
            component=x['component_id'],
            mouth=_opening_id(x),
            fit=x['fit'],
        )

    tips = {n: locate(v) for n, v in cfg['mouth_centers'].items()}
    names = {v['mouth']: n for n, v in tips.items() if v['mouth'] is not None}
    centers = [
        dict(
            name=f'junction_{i}',
            mouths=sorted(cfg['expected_terminal_groups'][i]),
            **locate(v),
        )
        for i, v in enumerate(cfg['junction_centers'])
    ]
    cells = {c['tetrahedron_id']: c['atom_indices'] for c in g['cells']}
    nodes = {
        n['id']: dict(
            witness_nm=n['witness_nm'], atom_indices=cells[n['tetrahedron_id']]
        )
        for n in g['nodes']
    }
    atoms = {a.source_id: a.center for a in model.atoms}
    for comp in comps:
        if comp['inference'] is not None:
            comp['evaluation'] = _evaluate(
                comp['inference'],
                nodes,
                atoms,
                centers,
                names,
                {n: (v['mouth'], v['region_ids']) for n, v in tips.items()},
                Fraction(scale) / 2,
            )
    return dict(
        case=case,
        input_sha256=DIGESTS[case],
        reference_sha256=REF_SHA[case],
        protocol_sha256=sha256(PROTOCOL.read_bytes()).hexdigest(),
        model_sha256=model.digest,
        backend=backend,
        probe_nm=float(model.probe),
        components=comps,
        finite_components=len(comps),
        openings=len(g['openings']),
        region_count=len(nodes),
        mouth_anchors=tips,
        junction_anchors=centers,
        regions=nodes,
        reference_inventory_matches=(
            model.digest == ref['model_sha256']
            and len(comps) == ref['regions']
            and len(g['openings']) == ref['openings']
            and len(names) == len(tips)
            and len({v['component'] for v in (*tips.values(), *centers)}) == 1
            and all(
                v['fit'] == 'free' and v['component'] is not None
                for v in (*tips.values(), *centers)
            )
        ),
        result_key=data.dfn.parameters['result_key'],
        input_attribution=get_attribution(data),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=[Y, *DIGESTS])
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(observe(args.case, backend=args.backend), indent=1, sort_keys=True)
        + '\n'
    )
