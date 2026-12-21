"""Propose sections, certify their effect, and measure selected spatial parts."""

import argparse
import json
from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from time import perf_counter

from devtools.benchlab import bend_section_study as bend
from devtools.benchlab import curved_throat_study as curved
from devtools.benchlab import four_window_chamber_reference as chamber
from devtools.benchlab import junction_corridor as lattice
from devtools.benchlab import motif_qualification as qualification
from devtools.benchlab import side_arm_study as side
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bend_section_reference import CellSections
from devtools.benchlab.catalog_topology import run
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_reference import Y, input_profile
from devtools.benchlab.probe_access_volumes import _check_model, _sum
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.section_partition_reference import opening_correspondence, verify
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._component_graph import _distances, _incidence
from topomt.dfnd.core.probe_regions import along, cross, sub

PROTOCOL = '6b7d0934571297cad8d90079039e3a8f6fd2066e54ac7e18d6daea2ab715d595'
REFINEMENT = '2f5935bec6d1700c49c975f2ad33c11ee90ed5245025cd4eb4dc58eebc06c618'
CASES = ('bend', 'y', 'lattices', 'side_arms', 'chamber', 'threshold')


def _point(v):
    return point(tuple(map(F, v)))


def _detached(report):
    """Keep raw units and outward bounds in the replay protocol."""

    def bounds(pair):
        values = tuple(F(puw.get_value(q, to_unit='nm**3')) for q in pair)
        if values[1] - values[0] > F(1, 10**9):
            raise ArithmeticError('Volume interval exceeds the registered width')
        return list(map(str, values))

    return {
        k: report[k]
        for k in (
            'result_key',
            'mesh_key',
            'position_nm',
            'normal',
            'status',
            'reason',
            'selected_portal',
            'portals',
            'remaining_components',
        )
    } | dict(
        parts={
            i: dict(
                side=row['side'],
                opening_ids=row['opening_ids'],
                witness_nm=row['witness_nm'],
                volume_nm3=bounds(row['volume_interval'])
                if row['volume_interval']
                else None,
                regions={r: bounds(v) for r, v in row['regions'].items()},
            )
            for i, row in report['parts'].items()
        }
    )


def _checker(model, data, certificate, expected=None):
    _check_model(data, model)
    proof = certificate if certificate is not None else topology_certificate(model)
    if expected is not None and record_digest(proof) != expected:
        raise ValueError('Changed independent topology certificate')
    solver = CellSections(model, proof)
    return solver, opening_correspondence(solver, data)


def _observe(topo, parent, solver, openings, position, normal, *, volumes=False):
    start = perf_counter()
    native = topo.get_feature_section_partition(
        parent.feature_id,
        puw.quantity(list(position), 'nm'),
        normal,
        include_volumes=volumes,
    )
    elapsed = perf_counter() - start
    if native['status'] == 'unavailable':
        raise ArithmeticError('A proposed section lacks a free interior station')
    verified = verify(solver, native, openings)
    print(f'{parent.feature_id} {native["status"]} {elapsed:.3f} s native', flush=True)
    return _detached(native) | dict(reference=verified)


def _capture(model, backend):
    topo, initial, parents, timing = qualification._capture(model, backend)
    print(
        f'detection {timing["detection_s"]:.3f} s, registration {timing["registration_s"]:.3f} s',
        flush=True,
    )
    return topo, initial, parents


def _bend(backend, certificate):
    record = _read(curved.CASE / 'throat_refinement_v1.json.gz', REFINEMENT)
    model, route, _ = bend.inputs()
    topo = run(bend.center.CASE, 1.4, backend=backend)
    (parent,) = topo.get_features(by='type', value='channel')
    data = topo.dfnd
    if record['result_key'] != data.dfn.parameters['result_key']:
        raise ValueError('The proposed sections belong to a different bend')
    path = bend.center._path(route['metrics'])
    # Freeze candidates from the route measurements, before slicing the proof.
    proposals = [
        (f'area_{span}', _point(r['position_nm']), tuple(r['normal']))
        for span, rows in record['area_minima'].items()
        for r in rows
    ]
    for hit in record['clearance']['limits']:
        i = hit['segment']
        a, b = path[i : i + 2]
        proposals.append(('clearance', along(a, b, F(hit['t'])), sub(b, a)))
    solver, openings = _checker(
        model, data, certificate, curved._archive()['certificate_sha256']
    )
    return {k: _observe(topo, parent, solver, openings, p, n) for k, p, n in proposals}


def _frontiers(data, component, cut):
    adj, edges, mouths = _incidence(data.dfn.region_graph, component)
    graph = data.dfn.region_graph
    vertices = {
        int(i): tuple(map(F, p))
        for i, p in zip(
            data.network.atom_indices_map, data.network.atom_coords, strict=True
        )
    }
    zones = set().union(*(set(zone) for zone in cut['zones']))
    for arm in cut['residual']:
        if len(arm['mouths']) != 1:
            continue
        (oid,) = arm['mouths']
        distances = _distances(adj, mouths[oid])
        boundary = [
            (distances[node], pid)
            for node in arm['regions']
            for neighbor in adj[node] & zones
            for pid in edges[tuple(sorted((node, neighbor)))]['patch_ids']
        ]
        if not boundary:
            raise ArithmeticError('An inferred arm has no physical frontier')
        best = min(d for d, _ in boundary)
        front = sorted({pid for d, pid in boundary if d == best})
        patches = []
        for pid in front:
            patch = graph['patches'][pid]
            a, b, c = [vertices[i] for i in patch['atom_indices']]
            patches.append(
                (pid, _point(patch['witness_nm']), cross(sub(b, a), sub(c, a)))
            )
        yield oid, patches


def _y(backend, certificate):
    model, _ = input_profile(Y)
    topo = run(Y, 2.4, backend=backend)
    (parent,) = topo.get_features(by='type', value='channel')
    record = topo.get_feature_junction_candidates(parent.feature_id)
    comp = topo.dfnd.dfn.region_graph['components'][record['component_id'] - 1]
    proposals = list(_frontiers(topo.dfnd, comp, record['inference']['initial']))
    solver, openings = _checker(model, topo.dfnd, certificate)
    result = {}
    for target, patches in proposals:
        result[target] = {}
        for pid, p, n in patches:
            observed = _observe(topo, parent, solver, openings, p, n)
            observed['isolates_requested_arm'] = any(
                g['opening_ids'] == [target] for g in observed['remaining_components']
            )
            result[target][pid] = observed
    return result


def _fixed_lattice(case, backend):
    model, _, _ = lattice.atomic_fixture(case)
    topo, initial, (parent,) = _capture(model, backend)
    solver, openings = _checker(model, topo.dfnd, None)
    observed = _observe(
        topo, parent, solver, openings, point((0, 0, 0)), (1, 0, 0), volumes=True
    )
    result = observed | dict(identity=qualification._state(topo, initial))
    if case == 'paired_channel_junctions':
        _, connector = lattice.reference_boxes(case)
        total, regions = regional_volumes(model, topo.dfnd.dfn.region_graph, connector)
        observed_roles = _read(
            lattice.CASE / 'physical_parts_v1.json.gz',
            '031aaf2f1b15e0fcacc51dead84594e1277122436ff8ac0fd34c3f3874868f63',
        )
        tube.common(
            total,
            tube._interval(
                observed_roles['cases'][case]['roles']['connector']['volume_nm3']
            ),
        )
        crossings = []
        for x in (connector.lower[0], connector.upper[0]):
            tested = _observe(
                topo, parent, solver, openings, point((x, 0, 0)), (1, 0, 0)
            )
            if tested['status'] != 'separating' or len(tested['portals']) != 1:
                raise ArithmeticError('A declared connector boundary leaves a bypass')
            crossings.append(tested)
        result['connector'] = dict(
            volume_nm3=tube._save(total),
            regions_nm3={
                str(i): tube._save(v) for i, v in regions.items() if v.upper > 0
            },
            boundaries=crossings,
        )
    return result


def _side_arms(backend):
    reports = {}
    cases = {
        state: side.fixture(state)[0]
        for state in ('blind', 'rejoined', 'rejoined_left_blocked')
    }
    base = cases['rejoined']
    center = point((0, F(1, 4), 0))
    (identifier,) = [a.source_id for a in base.atoms if a.center == center]
    cases['rejoined_enlarged_wall'] = replace(
        base,
        atoms=tuple(
            replace(a, radius=F(17, 128)) if a.source_id == identifier else a
            for a in base.atoms
        ),
        source_sha256=record_digest(
            {'parent': base.digest, 'atom_id': identifier, 'radius_nm': '17/128'}
        ),
    )
    _, cfg, _ = side.fixture('rejoined')
    spacing = F(cfg['spacing_nm'])
    for path in ('direct_path', 'side_path'):
        stations = [point([spacing * x for x in row]) for row in cfg[path]]
        if not all(
            segment_is_free(cases['rejoined_enlarged_wall'], a, b)
            for a, b in pairwise(stations)
        ):
            raise ArithmeticError('The held-out wall change blocks a registered route')
    for state, model in cases.items():
        topo, initial, (parent,) = _capture(model, backend)
        before = qualification._state(topo, initial)
        solver, openings = _checker(model, topo.dfnd, None)
        observed = _observe(
            topo, parent, solver, openings, point((0, 0, 0)), (1, 0, 0), volumes=True
        )
        expected = (
            'bypass'
            if state in ('rejoined', 'rejoined_enlarged_wall')
            else 'separating'
        )
        if observed['status'] != expected or before != qualification._state(
            topo, initial
        ):
            raise ArithmeticError(
                'The side-arm control differs from its expected physical route'
            )
        reports[state] = observed | dict(identity=before)
    return reports


def _checked_total(observed, expected_by_side):
    for label, expected in expected_by_side.items():
        observed_parts = [
            tube._interval(row['volume_nm3'])
            for row in observed['parts'].values()
            if row['side'] == label
        ]
        tube.common(_sum(observed_parts), tube._interval(expected))


def _chamber(backend):
    archive = lattice._source(chamber.CASE / 'reference_v1.json', chamber.REFERENCE_SHA)
    box, tips, necks = chamber.registration()
    output = {}
    for probe in (0.09375, 0.1328125):
        model = chamber.fixture('chamber', probe)
        (record,) = [
            p for p in archive['profiles']['chamber'] if p['probe_nm'] == probe
        ]
        topo, initial, parents = _capture(model, backend)
        before = qualification._state(topo, initial)
        data = topo.dfnd
        graph = data.dfn.region_graph
        center = locate(data, tips['center'])
        (parent,) = [f for f in parents if center['region_ids'][0] in f.region_ids]
        central, contributions = regional_volumes(model, graph, box)
        tube.common(central, tube._interval(record['central']['volume_nm3']))
        rows = {}
        if all(point_is_free(model, p) for p in necks.values()):
            solver, openings = _checker(
                model, data, None, record['hull']['topology_sha256']
            )
            for name, p in necks.items():
                if name == 'center':
                    continue
                normal = tuple((v > 0) - (v < 0) for v in p)
                observed = _observe(topo, parent, solver, openings, p, normal)
                own = _opening(graph, locate(data, tips[name]))
                if not any(
                    row['opening_ids'] == [own]
                    for row in observed['remaining_components']
                ):
                    raise ArithmeticError(
                        'The chamber window did not isolate its original mouth'
                    )
                rows[name] = observed
        else:
            for name, p in necks.items():
                if name == 'center':
                    continue
                normal = tuple((v > 0) - (v < 0) for v in p)
                result = topo.get_feature_section_partition(
                    parent.feature_id, puw.quantity(list(p), 'nm'), normal
                )
                if result['status'] != 'unavailable':
                    raise ArithmeticError(
                        'A covered chamber window reports a usable station'
                    )
                rows[name] = _detached(result)
        if before != qualification._state(topo, initial):
            raise ArithmeticError('The section analysis changed the captured result')
        output[str(probe)] = dict(
            parts=rows,
            identity=before,
            central_volume_nm3=tube._save(central),
            central_regions_nm3={
                str(i): tube._save(v) for i, v in contributions.items() if v.upper > 0
            },
            original_center_openings=[r['id'] for r in center['openings']],
        )
    return output


def _threshold(backend):
    archive = _read(tube.CASE / 'throat_volumes_v1.json.gz', qualification.TUBE)[
        'cases'
    ]['narrow_interval']
    output = {}
    for stage in ('lower', 'upper'):
        model = replace(
            tube.ref.fixture('narrow_interval'), probe=F(archive['probes_nm'][stage])
        )
        topo, initial, parents = _capture(model, backend)
        before = qualification._state(topo, initial)
        independent = archive['meshes']['20']['states'][stage]['reference']
        p = point((F(-1, 4), 0, 0))
        if stage == 'lower':
            (parent,) = parents
            solver, openings = _checker(
                model, topo.dfnd, None, independent['whole']['topology_sha256']
            )
            observed = _observe(
                topo, parent, solver, openings, p, (1, 0, 0), volumes=True
            )
            _checked_total(
                observed,
                {
                    label: independent[side]['volume_nm3']
                    for label, side in zip(
                        ('negative', 'positive'), tube.SIDES, strict=True
                    )
                },
            )
        else:
            result = topo.get_feature_section_partition(
                parents[0].feature_id, puw.quantity(list(p), 'nm'), (1, 0, 0)
            )
            if point_is_free(model, p) or result['status'] != 'unavailable':
                raise ArithmeticError('The closed throat yielded a section')
            observed = _detached(result)
        if len(parents) != independent['whole'][
            'regions'
        ] or before != qualification._state(topo, initial):
            raise ArithmeticError(
                'Different finite ownership or changed capture at closure'
            )
        output[stage] = observed | dict(identity=before)
    return output


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args(argv)
    if (
        sha256((curved.CASE / 'section_partition_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The section partition protocol changed')
    if args.case in ('bend', 'y'):
        certificate = (
            json.loads(args.certificate.read_bytes()) if args.certificate else None
        )
        runner = _bend if args.case == 'bend' else _y
        results = runner(args.backend, certificate)
    elif args.case == 'lattices':
        results = {case: _fixed_lattice(case, args.backend) for case in lattice.CASES}
    else:
        runners = {
            'side_arms': _side_arms,
            'chamber': _chamber,
            'threshold': _threshold,
        }
        results = runners[args.case](args.backend)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.section-partition/1',
            case=args.case,
            protocol_sha256=PROTOCOL,
            results=results,
        ),
    )


if __name__ == '__main__':
    main()
