"""Delimit physical junctions and a connector from a verified graph band."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import junction_corridor as lattice
from devtools.benchlab.aperture import Sections
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.atomic_junction_reference import vacancy_corridors
from devtools.benchlab.boundary_alternatives import _comparison, compare
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.corridor_core import _approach, _fit_center, _minus, _unit
from devtools.benchlab.corridor_core_study import _point
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_physical_parts import _sites
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.section_partition_study import _capture, _checker
from devtools.benchlab.shape_study import locate
from devtools.benchlab.throat_volumes import _interval, _save, common
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from topomt.dfnd._component_graph import _incidence
from topomt.dfnd.feature_depth import _parent

PROTOCOL = '41a87ce07eb5015b38b881c5d78d3260dcc0959518f7711a88b5f858e20eaacf'
REFINEMENT = 'f4cd5ae4ca047e3edf3b9b0759076c293ed745eb553e7dd733680630ef8e3c0b'
VOLUMES = '031aaf2f1b15e0fcacc51dead84594e1277122436ff8ac0fd34c3f3874868f63'
OFFSETS = (F(1), F(2))
REFINED_OFFSETS = tuple(F(i, 4) for i in range(4, 9))


def assign_partition(
    candidate: dict,
    portals: dict,
    arms: list[list[int]],
    connector: str | None,
    *,
    prefix: str = '',
) -> dict:
    """Check complete pieces and exactly the predicted local arm incidences."""
    if candidate['status'] != 'separating':
        return dict(status=candidate['status'])
    pieces = candidate['pieces']
    expected_mouths = {o for group in arms for o in group}
    mouth_pieces = {
        piece['opening_ids'][0]: i
        for i, piece in enumerate(pieces)
        if len(piece['opening_ids']) == 1
    }
    if mouth_pieces.keys() != expected_mouths or sum(
        len(r['opening_ids']) for r in pieces
    ) != len(expected_mouths):
        return dict(status='wrong_exterior_arms')
    locations = {
        f'j{i}': candidate['anchors'].get(f'{prefix}j{i}') for i in range(len(arms))
    }
    if connector is not None:
        locations[connector] = candidate['anchors'].get(f'{prefix}{connector}')
    locations.update({f'm{o}': i for o, i in mouth_pieces.items()})
    if set(locations.values()) != set(range(len(pieces))) or len(locations) != len(
        pieces
    ):
        return dict(status='unresolved_piece_assignment')
    expected = {
        tuple(sorted((f'j{i}', f'm{o}'))) for i, ids in enumerate(arms) for o in ids
    }
    if connector is not None:
        expected.update(tuple(sorted((connector, f'j{i}'))) for i in range(len(arms)))
    owner = {
        part: role
        for role, index in locations.items()
        for part in pieces[index]['part_ids']
    }
    contacts: dict[tuple[str, str], list[int]] = {}
    for pid in candidate['blocked_portals']:
        a, b = (owner[p] for p in portals[pid]['part_ids'])
        if a != b:
            contacts.setdefault((min(a, b), max(a, b)), []).append(pid)
    if set(contacts) != expected:
        return dict(
            status='wrong_incidence', contacts=[list(v) for v in sorted(contacts)]
        )
    return dict(
        status='admitted',
        roles={name: pieces[i]['part_ids'] for name, i in locations.items()},
        portals={f'{a}/{b}': sorted(ids) for (a, b), ids in sorted(contacts.items())},
    )


def _centers(model, data, component, checker, graph, band):
    sections = Sections(model)
    approaches = {
        oid: _approach(model, sections, checker, graph, oid)
        for oid in component['opening_ids']
    }
    if any(row['status'] != 'checked' for row in approaches.values()):
        return dict(status='unresolved_approach', approaches=approaches)
    paths = {
        oid: [
            _point(p)
            for p in [row['seed_nm'], *(s['center_nm'] for s in row['stations'])]
        ]
        for oid, row in approaches.items()
    }
    fits = [
        _fit_center(model, data, component, {oid: paths[oid] for oid in ids}, 2)
        for ids in band['terminal_arms']
    ]
    out = dict(approaches=approaches, fits=fits)
    if any(row['status'] != 'localized' for row in fits):
        return dict(out, status='unresolved_fit')
    for row, zone in zip(fits, band['zones'], strict=True):
        native = locate(data, _point(row['center_nm']))
        if not set(native['region_ids']).intersection(zone):
            return dict(out, status='fit_outside_native_zone')
    return dict(out, status='localized')


def _stations(model, fits, bridge, offset):
    centers = [_point(row['center_nm']) for row in fits]
    stations = []
    for p, row in zip(centers, fits, strict=True):
        for path in row['routes'].values():
            direction = _minus(_point(path['points_nm'][-2]), p)
            if _squared(p, _point(path['points_nm'][-2])) <= offset**2:
                return None
            stations.append((along(p, _unit(direction), offset), direction))
    if bridge:
        a, b = centers
        if _squared(a, b) <= (2 * offset) ** 2 or not segment_is_free(model, a, b):
            return None
        for p, q in ((a, b), (b, a)):
            direction = _minus(q, p)
            stations.append((along(p, _unit(direction), offset), direction))
    return stations


def _observe(model, topo, parent, solver, offsets):
    graph, component = _parent(topo.dfnd, parent)
    adjacency, _, mouths = _incidence(graph, component)
    native = extent(adjacency, mouths)
    first = native['first_width']
    if first is None:
        return dict(status='unresolved_graph'), {}, {}
    (band,) = [r for r in native['widths'] if r['extra_hops'] == first and r['valid']]
    bridge = band['internal_corridors'] == [[0, 1]] and len(band['zones']) == 2
    fit = _centers(model, topo.dfnd, component, solver, graph, band)
    out = dict(
        fit,
        band=band,
        broader_widths=[
            dict(extra_hops=r['extra_hops'], degrees=r['degrees'])
            for r in native['widths']
            if r['extra_hops'] > first and r['valid']
        ],
    )
    if fit['status'] != 'localized' or (len(band['zones']) != 1 and not bridge):
        return out, {}, {}
    anchors = {f'j{i}': _point(r['center_nm']) for i, r in enumerate(fit['fits'])}
    if bridge:
        a, b = (anchors[k] for k in ('j0', 'j1'))
        anchors['bridge'] = point([(x + y) / 2 for x, y in zip(a, b, strict=True)])
    selections = {}
    missing = []
    for n in offsets:
        selection = _stations(model, fit['fits'], bridge, n * model.probe)
        name = f'{n}r'
        if selection:
            selections[name] = selection
        else:
            missing.append(name)
    return (
        dict(
            out,
            status='proposed' if selections else 'unresolved_boundaries',
            connector='bridge' if bridge else None,
            unavailable=missing,
            anchors=anchors,
            selections=selections,
        ),
        selections,
        anchors,
    )


def _reference_selections(model, spacing, holes, sites):
    graph, _ = vacancy_corridors(model, holes, spacing)
    owners = {tuple(site): role for role, members in sites.items() for site in members}
    return [
        (
            point([(x + y) * spacing / 2 for x, y in zip(a, b, strict=True)]),
            _minus(b, a),
        )
        for a, adjacent in sorted(graph.items())
        for b in sorted(adjacent)
        if a < b and owners[a] != owners[b]
    ]


def _reference_geometry(case, model, config, holes, openings, predicted_arms):
    reference = lattice._source(
        lattice.LAB / case / 'reference_v1.json', lattice.REF_SHA[case]
    )
    known = {name: openings[key] for name, key in reference['mouth_openings'].items()}
    sites = _sites(model, config, holes, reference, known)
    scale = F(config['spacing_nm'])
    by_arms = {
        frozenset(known[name] for name in ids): i
        for i, ids in enumerate(config['expected_terminal_groups'])
    }
    indices = [by_arms[frozenset(ids)] for ids in predicted_arms]
    anchors = {
        f'ref_j{i}': point([x * scale for x in config['junction_centers'][j]])
        for i, j in enumerate(indices)
    }
    if 'connector' in sites:
        (site,) = sites['connector']
        anchors['ref_bridge'] = point([x * scale for x in site])
    return (
        reference,
        _reference_selections(model, scale, holes, sites),
        anchors,
        indices,
    )


def _evaluate(case, prediction, report, indices):
    arms, bridge = prediction['band']['terminal_arms'], prediction['connector']
    portals = report['overlay']['portals']
    ref = assign_partition(
        report['candidates']['reference'], portals, arms, bridge, prefix='ref_'
    )
    if ref['status'] != 'admitted':
        raise ArithmeticError(f'Registered reference cuts did not pass: {ref}')
    volumes = {i: _interval(r) for i, r in report['part_volumes'].items()}
    expected = _read(lattice.CASE / 'physical_parts_v1.json.gz', VOLUMES)['cases'][
        case
    ]['roles']
    for name, ids in ref['roles'].items():
        if name == 'bridge':
            key = 'connector'
        elif name.startswith('j'):
            key = f'junction:{indices[int(name[1:])]}'
        else:
            key = f'arm:{name[1:]}'
        common(_sum(volumes[i] for i in ids), _interval(expected[key]['volume_nm3']))
    candidates = {}
    for label in prediction['selections']:
        raw = report['candidates'][label]
        result = assign_partition(raw, portals, arms, bridge)
        if result['status'] == 'admitted':
            overlaps = {
                role: _comparison(set(ids), set(ref['roles'][role]), volumes)
                for role, ids in result['roles'].items()
            }
            own = {
                role: _save(_sum(volumes[i] for i in ids))
                for role, ids in result['roles'].items()
            }
            misplaced = _save(
                _sum(_interval(v['volume']['only_left']) for v in overlaps.values())
            )
            result.update(overlaps=overlaps, volume_nm3=own, misplaced_nm3=misplaced)
        candidates[label] = result
    return dict(
        status='supported'
        if any(c['status'] == 'admitted' for c in candidates.values())
        else 'unresolved',
        reference=ref,
        candidates=candidates,
    )


def study(case, backend, certificate=None, *, refine=False):
    """Infer cuts, then evaluate them against the saved physical roles."""
    model, config, holes = lattice.atomic_fixture(case)
    topo, _, (parent,) = _capture(model, backend)
    state, features = _state(topo), topo.to_records()
    proof = certificate if certificate is not None else topology_certificate(model)
    solver, openings = _checker(model, topo.dfnd, proof)
    offsets = REFINED_OFFSETS if refine else OFFSETS
    prediction, choices, anchors = _observe(model, topo, parent, solver, offsets)
    serial = json.loads(json.dumps(prediction, default=str))
    out = dict(
        prediction=serial,
        prediction_sha256=record_digest(serial),
        result_key=topo.dfnd.dfn.parameters['result_key'],
        model_sha256=model.digest,
        certificate_sha256=record_digest(proof),
        capture=state,
    )
    print(f'{case}: {prediction["status"]}', flush=True)
    if choices:
        ref, stations, observers, indices = _reference_geometry(
            case, model, config, holes, openings, prediction['band']['terminal_arms']
        )
        if out['certificate_sha256'] != ref['topology_certificate_sha256']:
            raise ValueError('Changed full-hull certificate')
        report = compare(
            topo,
            parent,
            model,
            choices | {'reference': stations},
            anchors | observers,
            measure=True,
            certificate=proof,
        )
        out['comparison'] = report
        assessment = _evaluate(case, prediction, report, indices)
        if refine:
            assessment['first_admitted_offset_r'] = next(
                (
                    str(n)
                    for n in offsets
                    if assessment['candidates'].get(f'{n}r', {}).get('status')
                    == 'admitted'
                ),
                None,
            )
        out['assessment'] = assessment
    else:
        out['assessment'] = dict(status='unresolved')
    if _state(topo) != state or topo.to_records() != features:
        raise ArithmeticError('The comparison changed the captured analysis')
    return out


def main():
    """Write a BenchLab replay for one registered case."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=lattice.CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    parser.add_argument('--refine', action='store_true')
    args = parser.parse_args()
    protocol = lattice.CASE / 'inferred_boundaries_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed inferred-boundaries protocol')
    refinement = lattice.CASE / 'inferred_boundaries_refinement_protocol.md'
    if args.refine and sha256(refinement.read_bytes()).hexdigest() != REFINEMENT:
        raise ValueError('Changed inferred-boundaries refinement protocol')
    certificate = (
        json.loads(args.certificate.read_bytes()) if args.certificate else None
    )
    result = study(args.case, args.backend, certificate, refine=args.refine)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.inferred-junction-boundaries/1',
            case=args.case,
            protocol_sha256=PROTOCOL,
            refinement_sha256=REFINEMENT if args.refine else None,
            results=result,
        ),
    )


if __name__ == '__main__':
    main()
