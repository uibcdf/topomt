"""Transfer a direct terminal incidence check to a fork and chamber variants."""

import argparse
import json
from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab import cut_membership as membership
from devtools.benchlab import multiarm_chamber as staggered
from devtools.benchlab import narrow_junction_arm as narrow
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab import unequal_junction as fork
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.boundary_alternatives import _comparison, compare
from devtools.benchlab.boundary_alternatives_study import _owner, _run, _state
from devtools.benchlab.catalog_topology import run
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_reference import LAB, Y, input_profile
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.section_partition_study import _capture, _frontiers
from devtools.benchlab.shape_study import locate
from devtools.benchlab.terminal_incidence import assess_fan
from devtools.reference_validator.model import Box, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd._component_graph import _distances, _incidence

PROTOCOL = '4cae1e4021100dcc01a1f3affe93f06ef1d81ea01a02291e726e22bd8c81cf31'
CORE_PROTOCOL = '59ea9edfe327f1ae3107d1288c1b9f9073c5bbc474d2b0165156bb70cf05b5c3'
FORK = '9b925acea4bd0845e0dfba3df28472799b071e18272e9789d459f525db678c30'
NARROW = 'ed1220f8b9cf5d11f227924e846a90b6997d6c979ce55bf1ef122e82674d724c'
CHAMBERS = 'c9a0b8b25d57e78f8253b1cd9182fda41006da6a2aea7f9c177211793c8adb14'
CLOSURES = {
    'wide': '4b1ccff984a218fdaedd22a73689549fb06fd591fcb26abde5e0ab4c839b3190',
    'tight': '36d4a96a07a287596605296d8b78adef6c0715aaf1bbf12643d45ea6f0d73971',
}
Y_REPLAYS = {
    '235': '33fc315b447bb0bddd1240619f16fe2233c9b075b4790082889dfd157c3c6c63',
    '240': '800f0d3524ed582d97be68a405b59727e525755b614e9670530dfb661a42a2b3',
}
CASES = ('unequal', 'narrow', 'bend', 'wide', 'tight', 'y')


def _point(values):
    return point(list(map(F, values)))


def _core_witnesses(topo, parent):
    graph = topo.dfnd.dfn.region_graph
    (component,) = [
        c for c in graph['components'] if c['component_key'] == parent.component_key
    ]
    adj, _, mouths = _incidence(graph, component)
    distances = [_distances(adj, seeds) for seeds in mouths.values()]
    sums = {rid: sum(d[rid] for d in distances) for rid in adj}
    minimum = min(sums.values())
    witnesses = {
        f'graph_{rid}': _point(graph['nodes'][rid]['witness_nm'])
        for rid in sorted(r for r, d in sums.items() if d == minimum)
    }
    return witnesses, minimum


def _core_check(report, gate, witnesses, minimum):
    matches = {}
    supports = set()
    for name, status in gate['candidates'].items():
        candidate = report['candidates'][name]
        candidate_centers = []
        for core in status.get('centers', []):
            parts = core['parts']
            (piece,) = [
                i for i, p in enumerate(candidate['pieces']) if p['part_ids'] == parts
            ]
            anchors = candidate['anchors']
            inside = [n for n in witnesses if anchors[n] == piece]
            blocked = [n for n in witnesses if anchors[n] is None]
            outside = [
                n for n in witnesses if anchors[n] is not None and anchors[n] != piece
            ]
            if inside:
                supports.add(tuple(parts))
            candidate_centers.append(
                dict(
                    parts=parts,
                    graph_witnesses_inside=inside,
                    graph_witnesses_other_piece=outside,
                    graph_witnesses_blocked=blocked,
                    contains_reference_anchor=anchors['center'] == piece,
                )
            )
        if candidate_centers:
            matches[name] = candidate_centers
    return dict(
        protocol_sha256=CORE_PROTOCOL,
        minimum_hops=minimum,
        witnesses_nm={n: list(map(str, p)) for n, p in witnesses.items()},
        admitted_extents=len(gate['extents']),
        extents_with_graph_witness=[list(ids) for ids in sorted(supports)],
        candidates=matches,
    )


def _fork_model(case):
    if case == 'narrow':
        base, model, edit, design, holes = narrow.fixture()
        narrow.check_intervention(base, model, edit)
        expected = _read(narrow.CASE / 'observations_v1.json.gz', NARROW)['reference']
    else:
        name = fork.CASES[int(case == 'bend')]
        model, design, holes = fork.fixture(name)
        expected = _read(fork.CASE / 'observations_v1.json.gz', FORK)['cases'][name][
            'reference'
        ]
    return model, design, holes, expected


def _graph_cuts(topo, parent):
    junction = topo.get_feature_junction_candidates(parent.feature_id)
    if junction['status'] not in ('candidates', 'ambiguous'):
        raise ValueError('Expected a graph search with a preserved initial band')
    component = topo.dfnd.dfn.region_graph['components'][junction['component_id'] - 1]
    stations = {}
    originals = {}
    for name, cut in {
        'initial': junction['inference']['initial'],
        **junction['inference']['thinned'],
    }.items():
        rows = list(_frontiers(topo.dfnd, component, cut))
        for bundle in product(*(ss for _, ss in rows)):
            key = name + '/' + '-'.join(str(pid) for pid, _, _ in bundle)
            stations[key] = [(p, n) for _, p, n in bundle]
            originals[key] = {
                oid: row[0] for (oid, _), row in zip(rows, bundle, strict=True)
            }
    return stations, originals


def _fixture_cut(center, tips, spacing):
    stations = []
    for p in tips.values():
        normal = tuple((b > a) - (b < a) for a, b in zip(center, p, strict=True))
        if sum(abs(n) for n in normal) != 1:
            raise ValueError('Expected an axial reference arm')
        stations.append(
            (
                point(
                    [a + n * spacing / 2 for a, n in zip(center, normal, strict=True)]
                ),
                normal,
            )
        )
    return stations


def _signed_owners(report, gate, name, mapping):
    row = gate['candidates'][name]
    (core,) = row['centers']
    candidate = report['candidates'][name]
    groups = {tuple(piece['part_ids']): piece for piece in candidate['pieces']}
    bodies = {'chamber': groups[tuple(core['parts'])]}
    center = candidate['anchors']['center']
    if center is None or candidate['pieces'][center] != bodies['chamber']:
        raise ArithmeticError('The fixed central landmark belongs to another piece')
    for arm, oid in mapping.items():
        bodies[arm] = groups[tuple(row['arms'][oid])]
        observed = candidate['anchors'][arm]
        if observed is None or candidate['pieces'][observed] != bodies[arm]:
            raise ArithmeticError('A named mouth is outside its expected arm')
    return bodies


def _fork(case, backend, certificate=None):
    model, design, holes, frozen = _fork_model(case)
    topo, _, (parent,) = _capture(model, backend)
    proof = certificate if certificate is not None else topology_certificate(model)
    name = fork.CASES[int(case == 'bend')]
    checked = fork.reference(name, model, proof, design, holes)
    if (
        checked['certificate'] != frozen['certificate']
        or model.digest != frozen['model']
    ):
        raise ValueError('Different independently checked fork reference')
    graph = topo.dfnd.dfn.region_graph
    tips = {n: _point(p) for n, p in checked['tips_nm'].items()}
    mouths = {n: _opening(graph, locate(topo.dfnd, p)) for n, p in tips.items()}
    openings = graph['components'][0]['opening_ids']
    if set(mouths.values()) != set(openings) or len(tips) != len(openings):
        raise ArithmeticError('Named native openings differ from the independent fork')
    if case == 'bend':
        result = assess_fan({'opening_ids': openings})
        junction = topo.get_feature_junction_candidates(parent.feature_id)
        if (
            result['status'] != 'insufficient_openings'
            or junction['status'] != 'unavailable'
        ):
            raise ArithmeticError('The two-arm control did not abstain')
        return dict(
            model_sha256=model.digest,
            independent=checked,
            gate=result,
            capture=_state(topo),
        )
    stations, graph_patches = _graph_cuts(topo, parent)
    center = _point(checked['center_nm'])
    witnesses, count = _core_witnesses(topo, parent)
    station_group = stations | dict(
        voxel=_fixture_cut(center, tips, F(design['spacing_nm']))
    )
    report = _run(
        topo,
        parent,
        model,
        station_group,
        {'center': center, **tips, **witnesses},
        proof,
    )
    control = assess_fan(report, ['voxel'])
    expected = _signed_owners(report, control, 'voxel', mouths)['chamber']
    section_volume, _ = regional_volumes(
        model, graph, Box(*map(_point, checked['box_nm']))
    )
    tube.common(section_volume, tube._interval(expected['volume']))
    reference_parts = set(expected['part_ids'])
    gates = assess_fan(report, list(stations))
    weights = {
        part: tube._interval(vol) for part, vol in report['part_volumes'].items()
    }
    overlaps = []
    for support in gates['extents']:
        ids = set(support['parts'])
        a = support['candidates'][0]
        hit = report['candidates'][a]['anchors']['center']
        contains = (
            hit is not None
            and set(report['candidates'][a]['pieces'][hit]['part_ids']) == ids
        )
        overlaps.append(
            dict(
                support,
                contains_reference_anchor=contains,
                **_comparison(ids, reference_parts, weights),
            )
        )
    return dict(
        report=report,
        gate=gates,
        overlaps_with_voxel=overlaps,
        graph_frontiers=graph_patches,
        core_witness_check=_core_check(report, gates, witnesses, count),
        voxel_gate=control,
        named_openings=mouths,
        voxel_volume_nm3=tube._save(section_volume),
        independent=checked,
    )


def _closure_replay(variant, model, backend, known, anchors):
    cfg = staggered._config()
    cuts = {}
    for name in ('bound', 'late'):
        cut = replace(model, probe=F(cfg['probe_cuts_nm'][name]))
        topo, _, _ = _capture(cut, backend)
        data = topo.dfnd
        graph = data.dfn.region_graph
        locations = {}
        for label, p in anchors.items():
            hit = locate_anchor(data, puw.quantity(list(p), 'nm'))
            locations[label] = dict(
                free=hit['fit'] == 'free', region=hit['component_id']
            )
        independently = known['cuts'][name]
        topology = independently['topology']
        by_region = {c['id']: c['opening_ids'] for c in graph['components']}
        signature = staggered._signature(locations)
        if (
            cut.digest != topology['model_sha256']
            or signature[2]
            or signature != staggered._signature(topology['locations'])
            or sorted(map(len, by_region.values()))
            != sorted(map(len, topology['incidence'].values()))
        ):
            raise ArithmeticError(
                'Closure witness inventory differs from the frozen proof'
            )
        core = locations['center']['region']
        cuts[name] = dict(
            probe=dict(value=str(cut.probe), unit='nm'),
            model_sha256=cut.digest,
            witness_groups=signature[0],
            excluded_witnesses=signature[1],
            center_openings=by_region[core],
            east_inside=locations['east_1']['region'] == core,
            north_inside=locations['north_1']['region'] == core,
            independent_certificate_sha256=topology['topology_sha256'],
            capture=_state(topo),
        )
    at_bound = replace(model, probe=F(cfg['probe_cuts_nm']['bound']))
    domain = at_bound.domain
    actual = dict(
        east_path_free=segment_is_free(at_bound, anchors['center'], anchors['east_1']),
        north_inner_covered=not staggered.section_fits(
            at_bound, staggered._plane(domain, 1, F(cfg['north_inner_plane_nm']))
        ),
    )
    if any(known['radius_bound'][k] != value for k, value in actual.items()):
        raise ArithmeticError(f'The exact shared-radius witness changed in {variant}')
    return dict(cuts=cuts, radius_bound=actual)


def _chamber(variant, backend, certificate=None):
    prefix = 'tight_' if variant == 'tight' else ''
    model = staggered.reserve(tighter_north=bool(prefix))
    known = _read(staggered.CASE / f'{prefix}reference_v1.json.gz', CLOSURES[variant])
    coordinates = _read(
        staggered.CASE / f'{prefix}predictions_v1.json.gz', known['predictions_sha256']
    )
    probes = {k: _point(p) for k, p in coordinates['anchors_nm'].items()}
    base = _read(staggered.CASE / 'cut_membership_v1.json.gz', CHAMBERS)['cases'][
        variant
    ]
    if base['hull']['model_sha256'] != model.digest:
        raise ValueError('Different frozen staggered chamber')
    source = membership.inputs(variant)
    candidates = {}
    for entry in source['combinations']:
        ids = entry['candidates']
        label = ''.join(
            f'{arm[0].upper()}{i + 1}'
            for arm, i in zip(source['arm_order'], ids, strict=True)
        )
        if label not in base['families']['four']['cuts']:
            continue
        positions = []
        for arm, i in zip(source['arm_order'], ids, strict=True):
            axis, sign = staggered.DIRECTIONS[arm]
            dist = F(source['candidates'][arm][i]['station_nm'])
            n = tuple(sign if k == axis else 0 for k in range(3))
            positions.append((point([x * dist for x in n]), n))
        candidates[label] = positions
    if set(candidates) != set(base['families']['four']['cuts']):
        raise ValueError('Changed frozen four chamber alternatives')
    topo, _, parents = _capture(model, backend)
    parent = _owner(topo, parents, probes['center'])
    tips = {name: probes[f'{name}_mouth'] for name in staggered.DIRECTIONS}
    report = _run(
        topo,
        parent,
        model,
        candidates,
        {'center': probes['center'], **tips},
        certificate,
    )
    if report['reference']['certificate_sha256'] != base['hull']['topology_sha256']:
        raise ValueError('Different independent chamber proof')
    graph = topo.dfnd.dfn.region_graph
    mouth_ids = {a: _opening(graph, locate(topo.dfnd, p)) for a, p in tips.items()}
    accepted = assess_fan(report)
    local = assess_fan(report, list(base['families']['qualified']['cuts']))
    for n, expected in base['families']['four']['cuts'].items():
        named = _signed_owners(report, accepted, n, mouth_ids)
        for k, target in expected.items():
            tube.common(
                tube._interval(target['nm3']), tube._interval(named[k]['volume'])
            )
    for gate, family in ((accepted, 'four'), (local, 'qualified')):
        owner = base['families'][family]['owners']['chamber']
        for result, frozen in [
            ('common', 'fixed'),
            ('possible', 'possible'),
            ('disputed', 'variable'),
        ]:
            tube.common(
                tube._interval(gate['volumes'][result]),
                tube._interval(owner[frozen]['nm3']),
            )
    return dict(
        report=report,
        gate=accepted,
        local_gate=local,
        named_openings=mouth_ids,
        closure=_closure_replay(variant, model, backend, known, probes),
    )


def _y(backend):
    rows = {}
    for case, digest in Y_REPLAYS.items():
        row = _read(LAB / Y / f'boundary_alternatives_{case}_v1.json.gz', digest)[
            'results'
        ]
        score = assess_fan(row)
        topo = run(Y, row['probe_A'], backend=backend)
        (parent,) = topo.get_features(by='type', value='channel')
        model = replace(input_profile(Y)[0], probe=F(topo.dfnd.dfn.query.probe_radius))
        witnesses, minimum = _core_witnesses(topo, parent)
        stations = {
            n: [
                (_point(s['position_nm']), tuple(map(F, s['normal']))) for s in sections
            ]
            for n, sections in row['sections'].items()
        }
        replay = compare(
            topo,
            parent,
            model,
            stations,
            {'center': _point(row['anchors_nm']['center']), **witnesses},
            measure=False,
            check_reference=False,
        )
        if (
            row['result_key'] != replay['result_key']
            or row['model_sha256'] != replay['model_sha256']
            or assess_fan(replay)['extents'] != score['extents']
        ):
            raise ArithmeticError(
                'The witness check changed the independently verified Y arrangement'
            )
        for name, current in replay['candidates'].items():
            saved = row['candidates'][name]
            geometry = [
                {k: v for k, v in p.items() if k != 'volume'} for p in saved['pieces']
            ]
            if (
                saved['blocked_portals'] != current['blocked_portals']
                or geometry != current['pieces']
                or saved['anchors']['center'] != current['anchors']['center']
            ):
                raise ArithmeticError(
                    'The witness check changed a frozen partition of the Y'
                )
        rows[case] = dict(
            probe_A=row['probe_A'],
            gate=score,
            source_sha256=digest,
            core_witness_check=_core_check(replay, score, witnesses, minimum),
        )
    return rows


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    parser.add_argument('--write-certificate', type=Path)
    args = parser.parse_args(argv)
    if (
        sha256((fork.CASE / 'incidence_gate_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
        or sha256((fork.CASE / 'core_witness_protocol.md').read_bytes()).hexdigest()
        != CORE_PROTOCOL
    ):
        raise ValueError('The terminal incidence protocol changed')
    proof = json.loads(args.certificate.read_bytes()) if args.certificate else None
    if args.write_certificate:
        if args.case == 'y' or proof is not None:
            parser.error(
                'An independent certificate needs one physical model and a fresh output'
            )
        model = (
            staggered.reserve(tighter_north=args.case == 'tight')
            if args.case in ('wide', 'tight')
            else _fork_model(args.case)[0]
        )
        proof = topology_certificate(model)
        with args.write_certificate.open('x') as stream:
            json.dump(proof, stream)
        print(f'Certificate {record_digest(proof)}', flush=True)
    if args.case == 'y':
        output = _y(args.backend)
    elif args.case in ('wide', 'tight'):
        output = _chamber(args.case, args.backend, proof)
    else:
        output = _fork(args.case, args.backend, proof)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.terminal-incidence/1',
            case=args.case,
            protocol_sha256=PROTOCOL,
            results=output,
        ),
    )


if __name__ == '__main__':
    main()
