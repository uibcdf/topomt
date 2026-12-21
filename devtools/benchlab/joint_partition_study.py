"""Check simultaneous sections and their regional volumes on four synthetic families."""

import argparse
import json
from collections.abc import Sequence
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path
from time import perf_counter

from devtools.benchlab import four_window_chamber_reference as chamber
from devtools.benchlab import junction_corridor as lattice
from devtools.benchlab import motif_qualification as qualification
from devtools.benchlab import side_arm_study as side
from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.catalog_topology import run
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.joint_partition_reference import verify_joint
from devtools.benchlab.junction_reference import Y, input_profile
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.benchlab.section_partition_study import _capture, _checker, _frontiers
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd.identity import _digest

PROTOCOL = 'a0b45195e1a80cc16b4f412bdbf0e110846ef6369c235d02de4a274e107e7dd9'


def _pack(report):
    def quantities(row):
        def volume(bounds):
            interval = tube._interval(
                [puw.get_value(v, to_unit='nm**3') for v in bounds]
            )
            tube._save(interval)
            return [str(interval.lower), str(interval.upper)]

        return {
            k: v for k, v in row.items() if k not in ('volume_interval', 'regions')
        } | dict(
            volume_nm3=volume(row['volume_interval'])
            if row['volume_interval']
            else None,
            regions={i: volume(bounds) for i, bounds in row['regions'].items()},
        )

    return {
        k: v
        for k, v in report.items()
        if k
        not in (
            'parts',
            'remaining_components',
            'source_attribution',
            'scientific_attribution',
        )
    } | dict(
        parts={k: quantities(row) for k, row in report['parts'].items()},
        remaining_components=list(map(quantities, report['remaining_components'])),
    )


def _observe(
    topo, parent, model, stations, certificate=None, *, volumes=False, expected=None
):
    before = topo.to_records()
    data = topo.dfnd
    sections = [(puw.quantity(list(p), 'nm'), n) for p, n in stations]
    start = perf_counter()
    native = topo.get_feature_joint_partition(parent.feature_id, sections)
    spatial_s = perf_counter() - start
    print(
        f'{parent.feature_id} {native["status"]}: topology {spatial_s:.3f} s',
        flush=True,
    )
    if native['status'] == 'unavailable':
        if any(point_is_free(model, p) for p, _ in stations):
            raise ArithmeticError('Unexpected unavailable stationary probe')
        if (
            native['unavailable_sections'] != list(range(len(stations)))
            or native['parts']
        ):
            raise ArithmeticError('An unavailable request yielded a partial partition')
        reference = None
    else:
        if volumes:
            start = perf_counter()
            measured = topo.get_feature_joint_partition(
                parent.feature_id, sections, include_volumes=True
            )
            print(f'topology and volume {perf_counter() - start:.3f} s', flush=True)
            if native != (
                measured
                | dict(
                    parts={
                        i: r | dict(regions={}, volume_interval=None)
                        for i, r in measured['parts'].items()
                    },
                    remaining_components=[
                        r | dict(regions={}, volume_interval=None)
                        for r in measured['remaining_components']
                    ],
                )
            ):
                raise ArithmeticError('Optional volumes changed topology')
            native = measured
        start = perf_counter()
        proof = certificate if certificate is not None else topology_certificate(model)
        solver, openings = _checker(model, data, proof, expected)
        reference = verify_joint(solver, proof, native, openings)
        print(f'independent replay {perf_counter() - start:.3f} s', flush=True)
    if before != topo.to_records():
        raise ArithmeticError('The partition changes the original Topography')
    return _pack(native) | dict(reference=reference, model_sha256=model.digest)


def _expected_arms(report, arms, boundaries):
    labels = sorted(len(row['opening_ids']) for row in report['remaining_components'])
    if labels != sorted([0, *arms]):
        raise ArithmeticError(
            f'Unexpected original mouths after the joint cut: {labels}'
        )
    (central,) = [
        row for row in report['remaining_components'] if not row['opening_ids']
    ]
    if len(central['boundary_portal_ids']) != boundaries:
        raise ArithmeticError('Unexpected separating physical section count')
    return central


def _box_volume(row, topo, model, box, frozen_interval):
    measured, regions = regional_volumes(model, topo.dfnd.dfn.region_graph, box)
    overlap = tube.common(
        measured, tube._interval(row['volume_nm3']), tube._interval(frozen_interval)
    )
    if set(row['regions']) != {i for i, v in regions.items() if v.upper > 0}:
        raise ArithmeticError(
            'Different original region incidences for the delimited room'
        )
    for i, bounds in row['regions'].items():
        tube.common(tube._interval(bounds), regions[i])
    tube.common(overlap, _sum(tube._interval(v) for v in row['regions'].values()))
    return tube._save(overlap)


def _y(backend, certificate):
    model, _ = input_profile(Y)
    topo = run(Y, 2.4, backend=backend)
    (parent,) = topo.get_features(by='type', value='channel')

    def capture_identity():
        data = topo.dfnd
        return dict(
            wet_key=_digest('wet', data.dfn.region_graph),
            dry_key=_digest(
                'dry',
                [
                    component.raw_record
                    for key, component in data.dfn.components.items()
                    if key.startswith('DRY-')
                ],
            ),
        )

    before = capture_identity()
    record = topo.get_feature_junction_candidates(parent.feature_id)
    comp = topo.dfnd.dfn.region_graph['components'][record['component_id'] - 1]
    proposals = list(_frontiers(topo.dfnd, comp, record['inference']['initial']))
    combinations = []
    for choices in product(*(options for _, options in proposals)):
        report = _observe(
            topo,
            parent,
            model,
            [(p, n) for _, p, n in choices],
            certificate,
            volumes=True,
        )
        central = _expected_arms(report, [1, 1, 1], 3)
        combinations.append(
            dict(
                proposals=[
                    [oid, choice[0]]
                    for (oid, _), choice in zip(proposals, choices, strict=True)
                ],
                center_volume_nm3=central['volume_nm3'],
                joint=report,
            )
        )
    if before != capture_identity():
        raise ArithmeticError('Changed Y capture identity')
    return dict(combinations=combinations, identity=before)


def _connector(backend, certificate):
    case = 'paired_channel_junctions'
    model, _, _ = lattice.atomic_fixture(case)
    topo, initial, (parent,) = _capture(model, backend)
    before = qualification._state(topo, initial)
    _, connector = lattice.reference_boxes(case)
    report = _observe(
        topo,
        parent,
        model,
        [
            (point((x, 0, 0)), (1, 0, 0))
            for x in (connector.lower[0], connector.upper[0])
        ],
        certificate,
        volumes=True,
    )
    center = _expected_arms(report, [2, 2], 2)
    frozen = _read(
        lattice.CASE / 'physical_parts_v1.json.gz',
        '031aaf2f1b15e0fcacc51dead84594e1277122436ff8ac0fd34c3f3874868f63',
    )['cases'][case]['roles']['connector']['volume_nm3']
    agreement = _box_volume(center, topo, model, connector, frozen)
    if before != qualification._state(topo, initial):
        raise ArithmeticError('Changed capture identity')
    return dict(joint=report, identity=before, checked_center_volume_nm3=agreement)


def _chamber(backend, certificate):
    archive = lattice._source(chamber.CASE / 'reference_v1.json', chamber.REFERENCE_SHA)
    box, tips, necks = chamber.registration()
    stations = [
        (p, tuple((v > 0) - (v < 0) for v in p))
        for name, p in necks.items()
        if name != 'center'
    ]
    result = {}
    for probe in (0.09375, 0.1328125):
        model = chamber.fixture('chamber', probe)
        (record,) = [
            p for p in archive['profiles']['chamber'] if p['probe_nm'] == probe
        ]
        topo, initial, parents = _capture(model, backend)
        before = qualification._state(topo, initial)
        center = locate(topo.dfnd, tips['center'])
        (parent,) = [f for f in parents if center['region_ids'][0] in f.region_ids]
        observed = _observe(
            topo,
            parent,
            model,
            stations,
            certificate,
            volumes=True,
            expected=record['hull']['topology_sha256'],
        )
        row = dict(joint=observed, identity=before)
        if probe == 0.09375:
            centre = _expected_arms(observed, [1, 1, 1, 1], 4)
            row['checked_center_volume_nm3'] = _box_volume(
                centre, topo, model, box, record['central']['volume_nm3']
            )
        if before != qualification._state(topo, initial):
            raise ArithmeticError('Changed capture identity')
        result[str(probe)] = row
    return result


def _rejoin(backend, certificate):
    base, config, _ = side.fixture('rejoined')
    previous = point((0, F(1, 4), 0))
    moved = point((F(1, 128), F(1, 4), 0))
    radius = F(17, 128)
    (atom,) = [a for a in base.atoms if a.center == previous]
    reserved = replace(
        base,
        atoms=tuple(
            replace(a, center=moved, radius=radius)
            if a.source_id == atom.source_id
            else a
            for a in base.atoms
        ),
        source_sha256=record_digest(
            dict(
                parent=base.digest,
                atom=atom.source_id,
                center_nm=list(map(str, moved)),
                radius_nm=str(radius),
            )
        ),
    )
    spacing = F(config['spacing_nm'])
    for path in ('direct_path', 'side_path'):
        stations = [point([spacing * x for x in row]) for row in config[path]]
        if not all(segment_is_free(reserved, a, b) for a, b in pairwise(stations)):
            raise ArithmeticError('Reserved wall change blocked a registered route')
    stations = [(point((0, y, 0)), (1, 0, 0)) for y in (0, F(1, 2))]
    output = {}
    for name, model in [('rejoined', base), ('reserved', reserved)]:
        topo, initial, (parent,) = _capture(model, backend)
        before = qualification._state(topo, initial)
        singles = [
            topo.get_feature_section_partition(
                parent.feature_id, puw.quantity(list(p), 'nm'), n
            )['status']
            for p, n in stations
        ]
        joint = _observe(topo, parent, model, stations, certificate, volumes=True)
        if singles != ['bypass'] * 2 or sorted(
            len(row['opening_ids']) for row in joint['remaining_components']
        ) != [1, 1]:
            raise ArithmeticError('Unexpected routes around the selected crossings')
        if before != qualification._state(topo, initial):
            raise ArithmeticError('Changed capture identity')
        output[name] = dict(individual_status=singles, joint=joint, identity=before)
    return output


def main(argv: Sequence[str] | None = None) -> None:
    runners = {'y': _y, 'connector': _connector, 'chamber': _chamber, 'rejoin': _rejoin}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=runners)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args(argv)
    if (
        sha256((chamber.CASE / 'joint_partition_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The joint partition protocol changed')
    proof = json.loads(args.certificate.read_bytes()) if args.certificate else None
    result = runners[args.case](args.backend, proof)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.joint-partition/1',
            case=args.case,
            protocol_sha256=PROTOCOL,
            results=result,
        ),
    )


if __name__ == '__main__':
    main()
