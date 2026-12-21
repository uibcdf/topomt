"""Infer interior attachments on the straight two-mouth side-arm panel."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import side_arm_reference as side
from devtools.benchlab.aperture import Sections
from devtools.benchlab.boundary_alternatives import _comparison, compare
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.corridor_core import _approach, _centroid, _minus, _unit
from devtools.benchlab.corridor_core_study import _point, _test_frame
from devtools.benchlab.corridor_path import _pair, _witness, measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_arms_study import _source
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.section_partition_study import _capture, _checker
from devtools.benchlab.shape_study import locate
from devtools.benchlab.side_arm_study import REF_SHA
from devtools.benchlab.throat_volumes import _interval, _save
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.verify.polytope import _cross, _dot
from topomt.dfnd.feature_depth import _parent

PROTOCOL = '29c35d8c9ea6dbc0b0dbf460d4433faf74bc77cbcb0dc3a08189b50b57c4cbfb'
CASES = (*side.STATES, 'bend')


def area_contenders(areas: dict) -> list[str]:
    """Keep every cut whose area can attain the minimum within checked bounds."""
    if not areas:
        return []
    bounds = {n: _interval(v) for n, v in areas.items()}
    upper = min(x.upper for x in bounds.values())
    return [name for name, value in bounds.items() if value.lower <= upper]


def side_piece(
    candidate: dict, portals: dict, mouths: list[int], distal: list[str]
) -> dict:
    """Require a separate mouthless piece and every blocked portal on its boundary."""
    if candidate['status'] != 'separating':
        return dict(status=candidate['status'])
    pieces = candidate['pieces']
    if len(pieces) != 2 or sorted(row['opening_ids'] for row in pieces) != [
        [],
        sorted(mouths),
    ]:
        return dict(status='unsupported_split')
    (i,) = [j for j, row in enumerate(pieces) if not row['opening_ids']]
    if not distal or any(candidate['anchors'].get(key) != i for key in distal):
        return dict(status='lost_distal_support')
    side_parts = pieces[i]['part_ids']
    blocked = candidate['blocked_portals']
    if not blocked or any(
        len(set(portals[p]['part_ids']).intersection(side_parts)) != 1 for p in blocked
    ):
        return dict(status='wrong_attachment')
    return dict(status='admitted', side_parts=side_parts, portals=blocked)


def _main_axis(model, sections, checker, graph, mouths):
    approaches = [_approach(model, sections, checker, graph, i) for i in mouths]
    out = dict(opening_ids=mouths, approaches=approaches)
    if any(row['status'] != 'checked' for row in approaches):
        return dict(out, status='unresolved_approach')
    ends = [
        [_point(row['seed_nm']), *(_point(s['center_nm']) for s in row['stations'])]
        for row in approaches
    ]
    a, b = (path[-1] for path in ends)
    chord = _minus(b, a)
    if not any(chord):
        return dict(out, status='unresolved_main_axis')
    left, right = (_minus(path[-1], path[-2]) for path in ends)
    if (
        any(_cross(chord, left))
        or any(_cross(chord, right))
        or (_dot(chord, left) <= 0 or _dot(chord, right) >= 0)
    ):
        return dict(out, status='unresolved_main_axis')
    path = measure(model, ends[0] + list(reversed(ends[1])))
    if not path['clear']:
        return dict(out, status='obstructed_main_axis')
    return dict(out, status='straight_main_axis', ends=[a, b], route=path)


def _maximum_excursion(model, positions, start, end):
    center = point([(x + y) / 2 for x, y in zip(start, end, strict=True)])
    axial = _minus(end, start)
    normals = {_unit(h[:3]) for h in domain_planes(model) if _dot(h[:3], axial) == 0}
    if not normals:
        return dict(status='unresolved_lateral_direction')
    reaches = {n: [(_dot(_minus(p, center), n), p) for p in positions] for n in normals}
    longest = max(x for profile in reaches.values() for x, _ in profile)
    if longest < 2 * model.probe:
        return dict(status='no_side_excursion', excursion_nm=str(longest))
    best = [n for n, row in reaches.items() if any(x == longest for x, _ in row)]
    if len(best) != 1:
        return dict(status='unresolved_lateral_direction', excursion_nm=str(longest))
    (direction,) = best
    return dict(
        status='supported',
        excursion_nm=longest,
        witnesses=sorted(
            {p for distance, p in reaches[direction] if distance == longest}
        ),
        normal=direction,
        origin=center,
    )


def _project(p, a, b):
    vector = _minus(b, a)
    z = _dot(_minus(p, a), vector) / _dot(vector, vector)
    return along(a, vector, z) if 0 < z < 1 else None


def _gate_patches(model, data, component_id, sections, checker, station, normal, ends):
    cut = sections.cut(station, normal)
    checked = checker.cut(station, normal)
    if len(cut.parts) != len(checked.parts):
        raise ArithmeticError(
            'Section component count differs from independent geometry'
        )
    gates = []
    for i, patch in enumerate(cut.parts):
        if locate(data, patch.witness)['component_id'] != component_id:
            continue
        center = _centroid(cut, i)
        projected = _project(center, *ends) if center is not None else None
        if projected is None or not segment_is_free(model, projected, center):
            return dict(status='unverified_root_segment'), cut
        slot = checked.locate(center)
        if slot is None or slot != checked.locate(patch.witness):
            raise ArithmeticError(
                'The native aperture centroid differs from its checked support'
            )
        gates.append(
            dict(
                patch=i,
                checked_patch=slot,
                center_nm=center,
                root_nm=projected,
                area_nm2=_pair(patch.area),
            )
        )
    if not gates:
        return dict(status='no_channel_patch'), cut
    return dict(
        status='measured',
        gates=gates,
        area_nm2=_pair(_sum(_interval(row['area_nm2']) for row in gates)),
    ), cut


def _candidate_sections(model, topo, parent, solver):
    graph, component = _parent(topo.dfnd, parent)
    sections = Sections(model)
    main = _main_axis(model, sections, solver, graph, component['opening_ids'])
    prediction = dict(main=main)
    if main['status'] != 'straight_main_axis':
        return dict(prediction, status=main['status']), {}, {}, {}
    positions = [
        _witness(n) for n in graph['nodes'] if n['id'] in component['region_ids']
    ]
    lateral = _maximum_excursion(model, positions, *main['ends'])
    prediction['lateral'] = lateral
    if lateral['status'] != 'supported':
        return dict(prediction, status=lateral['status']), {}, {}, {}
    witnesses = {f'far-{i}': p for i, p in enumerate(lateral['witnesses'])}
    proposals, cuts, scans = {}, {}, {}
    multiple = F(1)
    while multiple * model.probe <= lateral['excursion_nm'] / 2:
        name = f'{multiple}r'
        origin = along(lateral['origin'], lateral['normal'], model.probe * multiple)
        row, cut = _gate_patches(
            model,
            topo.dfnd,
            component['id'],
            sections,
            solver,
            origin,
            lateral['normal'],
            main['ends'],
        )
        scans[name] = dict(row, offset_nm=str(model.probe * multiple))
        if row['status'] == 'measured':
            proposals[name] = [
                (g['center_nm'], lateral['normal']) for g in row['gates']
            ]
            cuts[name] = cut
        multiple += F(1, 2)
    return (
        dict(
            prediction,
            scans=scans,
            status='proposed' if proposals else 'unresolved_sections',
        ),
        proposals,
        witnesses,
        cuts,
    )


def _qualify(prediction, report, witnesses, cuts):
    results, areas = {}, {}
    portals = report['overlay']['portals']
    for name, raw in report['candidates'].items():
        answer = side_piece(raw, portals, report['opening_ids'], list(witnesses))
        if answer['status'] == 'admitted':
            gates = prediction['scans'][name]['gates']
            expected = {g['patch'] for g in gates}
            admitted = {
                cuts[name].locate(_point(portals[pid]['witness_nm']))
                for pid in answer['portals']
            }
            if admitted != expected:
                raise ArithmeticError(
                    'Blocked spatial portals differ from the checked aperture inventory'
                )
            answer['roots_nm'] = [g['root_nm'] for g in gates]
            areas[name] = prediction['scans'][name]['area_nm2']
        results[name] = answer
    return dict(candidates=results, selected=area_contenders(areas))


def _reference(case, model, config, solver, opening_ids, certificate):
    folder = side.REJOINED if case.startswith('rejoined') else side.BLIND
    filename = (
        'left_blocked_reference_v1.json'
        if case.endswith('_blocked')
        else 'reference_v1.json'
    )
    ref = _source(folder / filename, REF_SHA[case])
    if ref['model_sha256'] != model.digest or ref[
        'topology_certificate_sha256'
    ] != record_digest(certificate):
        raise ValueError('Changed reference model or full-hull certificate')
    spacing = F(config['spacing_nm'])
    positions = {
        key: point([x * spacing for x in site])
        for key, site in config['anchors'].items()
    }
    observed = solver.checker.query_anchors(anchors=positions, pairs=[])['locations']
    if any(observed[key] != row for key, row in ref['locations'].items()) or {
        opening_ids[observed[n]['boundary_patch_id']] for n in ('west', 'east')
    } != set(opening_ids.values()):
        raise ArithmeticError(
            'Changed registered supports in the independent reference'
        )
    gates = ref['plane']['windows']
    return dict(
        gates=gates,
        spacing_nm=str(spacing),
        roots={key: positions[f'{key}_root'] for key in gates},
        cuts=[(positions[f'{key}_section'], (0, 1, 0)) for key in gates],
        distal=positions['distal'],
        topology_regions=ref['regions'],
        independent_reference_sha256=REF_SHA[case],
    )


def _evaluate(decision, report, reference, ends):
    volumes = {i: _interval(v) for i, v in report['part_volumes'].items()}
    candidates = report['candidates']
    portals = report['overlay']['portals']
    reference_piece = side_piece(
        candidates['reference'], portals, report['opening_ids'], ['reference_distal']
    )
    if reference_piece['status'] != 'admitted':
        raise ArithmeticError(
            f'Registered gate plane changed its branch incidence: {reference_piece}'
        )
    ref_ids = set(reference_piece['side_parts'])
    axis = _minus(ends[1], ends[0])

    def projection(p):
        return _dot(p, axis)

    expected = sorted(reference['roots'].values(), key=projection)
    half = F(reference['spacing_nm']) / 2
    scores = {}
    for name in decision['selected']:
        cut = side_piece(
            candidates[name], portals, report['opening_ids'], ['reference_distal']
        )
        if cut['status'] != 'admitted':
            scores[name] = dict(status=cut['status'])
            continue
        root_positions = sorted(
            decision['candidates'][name]['roots_nm'], key=projection
        )
        actual = set(cut['side_parts'])
        roots = [
            dict(
                predicted_nm=p,
                reference_nm=q,
                error_nm=_pair(_sqrt(_squared(p, q), 128)),
                in_reference_voxel=max(map(abs, _minus(p, q))) <= half,
            )
            for p, q in zip(root_positions, expected)
        ]
        correct = len(root_positions) == len(expected) and all(
            r['in_reference_voxel'] for r in roots
        )
        scores[name] = dict(
            status='passed' if correct else 'failed',
            roots=roots,
            observed_root_count=len(root_positions),
            branch_volume_nm3=_save(_sum(volumes[i] for i in actual)),
            branch_overlap=_comparison(actual, ref_ids, volumes),
        )
    return dict(
        status='passed'
        if all(c['status'] == 'passed' for c in scores.values())
        else 'failed',
        reference_branch_volume_nm3=_save(_sum(volumes[i] for i in ref_ids)),
        selections=scores,
    )


def study(case, backend, certificate=None):
    """Infer a branch before consulting the registered attachment coordinates."""
    if case == 'bend':
        topo, model, _ = _test_frame(case, backend)
    else:
        model, config, _ = side.fixture(case)
        topo, _, _ = _capture(model, backend)
    (parent,) = topo.get_features(by='type', value='channel')
    before, features = _state(topo), topo.to_records()
    proof = certificate if certificate is not None else topology_certificate(model)
    solver, openings = _checker(model, topo.dfnd, proof)
    prediction, sections, witnesses, cuts = _candidate_sections(
        model, topo, parent, solver
    )
    print(f'{case}: {prediction["status"]}', flush=True)
    predicted = {}
    decision = dict(candidates={}, selected=[])
    if sections:
        predicted = compare(
            topo,
            parent,
            model,
            sections,
            witnesses,
            measure=False,
            certificate=proof,
        )
        decision = _qualify(prediction, predicted, witnesses, cuts)
    frozen = json.loads(
        json.dumps(dict(prediction=prediction, decision=decision), default=str)
    )
    out = dict(
        frozen,
        prediction_sha256=record_digest(frozen),
        wet_and_dry=before,
        model_sha256=model.digest,
        result_key=topo.dfnd.dfn.parameters['result_key'],
        certificate_sha256=record_digest(proof),
    )
    if predicted:
        out['proposed_sections'] = predicted
    if case == 'bend':
        abstained = prediction['status'] in (
            'unresolved_approach',
            'unresolved_main_axis',
        )
        assessment = dict(
            status='passed' if abstained and not decision['selected'] else 'failed'
        )
    else:
        reference = _reference(case, model, config, solver, openings, proof)
        out['reference'] = reference
        selected = decision['selected']
        if selected and reference['gates']:
            measured = compare(
                topo,
                parent,
                model,
                {n: sections[n] for n in selected} | {'reference': reference['cuts']},
                witnesses | {'reference_distal': reference['distal']},
                measure=True,
                certificate=proof,
            )
            out['measured'] = measured
            assessment = _evaluate(
                decision, measured, reference, prediction['main']['ends']
            )
        elif not reference['gates']:
            (_, channel) = _parent(topo.dfnd, parent)
            distal = locate(topo.dfnd, reference['distal'])
            voids = topo.get_features(by='type', value='void')
            isolated = (
                distal['component_id'] is not None
                and distal['component_id'] != channel['id']
                and len(voids) == 1
            )
            correct = (
                prediction['status'] == 'no_side_excursion'
                and not selected
                and isolated
            )
            assessment = dict(
                status='passed' if correct else 'failed', separate_void=isolated
            )
        else:
            assessment = dict(status='unresolved')
    out['assessment'] = assessment
    if _state(topo) != before or topo.to_records() != features:
        raise ArithmeticError('The side-arm study changed the captured analysis')
    return json.loads(json.dumps(out, default=str))


def main():
    """Write one verified side-arm replay."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args()
    if (
        sha256((side.BLIND / 'inferred_roots_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed side-root protocol')
    certificate = (
        json.loads(args.certificate.read_bytes()) if args.certificate else None
    )
    result = study(args.case, args.backend, certificate)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.inferred-side-roots/1',
            protocol_sha256=PROTOCOL,
            case=args.case,
            results=result,
        ),
    )


if __name__ == '__main__':
    main()
