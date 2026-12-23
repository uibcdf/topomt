"""Check whether portal and mouth incidence determine a nonaxial chamber."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import atomic_junction_reference as lattice
from devtools.benchlab import four_window_elbows as elbow
from devtools.benchlab import joint_partition_study as joint
from devtools.benchlab import motif_qualification as capture
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.elbow_evaluation import landmarks
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.joint_partition_reference import verify_joint
from devtools.benchlab.section_partition_study import _checker
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import Box, Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw

PROTOCOL = '43e5f45fb6de407a2c60069c4792822f51aa5dfd941b7504a6f6630cffcbadaa'
WALL_PROTOCOL = 'e2b3dd43a49bb6065887ac2a0ca2e73ecd92de88c6323984f20d32ac6ac87220'
CASES = ('near_elbow', 'stepped_outlet', 'stepped_wall')
FRACTIONS = (F(3, 8), F(1, 2), F(5, 8))


def central_piece(report: dict, mouths_by_plane: dict[int, int]) -> dict | None:
    """Require four blocked portals connecting a center to distinct mouths."""
    if report['status'] != 'separating':
        return None
    groups = report['remaining_components']
    centers = [g for g in groups if not g['opening_ids']]
    if len(centers) != 1 or len(groups) != 1 + len(mouths_by_plane):
        return None
    (center,) = centers
    if len(center['boundary_portal_ids']) != len(mouths_by_plane):
        return None
    owners = {pid: g for g in groups for pid in g['part_ids']}
    matched = {}
    for portal in center['boundary_portal_ids']:
        patch = report['portals'][portal]
        other = [owners[pid] for pid in patch['part_ids'] if owners[pid] is not center]
        if len(other) != 1 or len(other[0]['opening_ids']) != 1:
            return None
        matched[patch['plane_id']] = other[0]['opening_ids'][0]
    return center if matched == mouths_by_plane else None


def extent_envelope(volumes: list[tuple[F, F]]) -> dict:
    """Summarize ordered nested supports with outward volume differences."""
    if not volumes:
        return dict(status='no_supported_boundary')
    early, late = volumes[0], volumes[-1]
    if any(not 0 < low <= high for low, high in volumes) or any(
        left[0] > right[1] for left, right in pairwise(volumes)
    ):
        raise ArithmeticError('Certified nested volumes are out of order')
    delta = (
        (max(F(0), late[0] - early[1]), late[1] - early[0])
        if len(volumes) > 1
        else (F(0), F(0))
    )
    status = 'one_sampled_boundary'
    if len(volumes) > 1:
        status = 'ambiguous_boundary' if delta[0] > 0 else 'difference_unresolved'
    return dict(
        status=status,
        common_volume_nm3=list(map(str, early)),
        possible_volume_nm3=list(map(str, late)),
        variable_volume_nm3=list(map(str, delta)),
    )


def _inputs(case: str) -> tuple[Model, dict, dict, Box]:
    if case not in CASES:
        raise ValueError(f'Unknown nonaxial case {case}')
    path = elbow.CASE / 'nonaxial_admission_protocol.md'
    if sha256(path.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed nonaxial chamber protocol')
    box, paths, necks = landmarks('near_elbow')
    source = elbow.model('near_elbow', 0.09375)
    if case == 'near_elbow':
        return source, paths, necks, box
    cfg = elbow.config()
    step = [[0, 0, 0], [2, 0, 0], [2, 1, 0], [4, 1, 0]]
    vacancies = lattice.vacant_sites([*cfg['fixed_vacant_segments'], *pairwise(step)])
    new = lattice.lattice_model(
        dict(cfg, probe_radius_nm=0.09375),
        vacancies,
        record_digest(dict(protocol=PROTOCOL, step=step)),
    )
    paths['turned'] = [point([F(v, 4) for v in pos]) for pos in step]
    radii = {a.center: a.radius for a in source.atoms}
    new = replace(
        new,
        atoms=tuple(
            replace(a, radius=radii.get(a.center, a.radius)) for a in new.atoms
        ),
    )
    if case == 'stepped_wall':
        path = elbow.CASE / 'nonaxial_wall_control_protocol.md'
        if sha256(path.read_bytes()).hexdigest() != WALL_PROTOCOL:
            raise ValueError('Changed stepped wall protocol')
        site = point((F(1, 4), 0, F(1, 4)))
        (atom,) = [a for a in new.atoms if a.center == site and a.radius == F(1, 8)]
        new = replace(
            new,
            atoms=tuple(
                replace(a, radius=F(9, 64)) if a == atom else a for a in new.atoms
            ),
            source_sha256=record_digest(
                dict(parent=new.digest, wall_protocol=WALL_PROTOCOL)
            ),
        )
    return new, paths, necks, box


def _predictions(source, paths, necks, backend, *, fractions=FRACTIONS):
    topo, raw, parents, _ = capture._capture(source, backend)
    state, inventory = capture._state(topo, raw), topo.to_records()
    data = topo.dfnd
    graph = data.dfn.region_graph
    core, bend = paths['turned'][:2]
    hit = locate(data, core)
    (parent,) = [f for f in parents if hit['region_ids'][0] in f.region_ids]
    original_mouths = {
        key: _opening(graph, locate(data, route[-1])) for key, route in paths.items()
    }
    if None in original_mouths.values() or len(set(original_mouths.values())) != 4:
        raise ArithmeticError('The four paths do not end at distinct physical mouths')
    fixed = {n: necks[n] for n in ('west', 'north', 'south')}
    rows = []
    for fraction in fractions:
        position = point(
            [p + fraction * (q - p) for p, q in zip(core, bend, strict=True)]
        )
        by_position = {v: original_mouths[k] for k, v in fixed.items()}
        by_position[position] = original_mouths['turned']
        sections = [
            (puw.quantity(list(p), 'nm'), tuple((v > 0) - (v < 0) for v in p))
            for p in by_position
        ]
        report = topo.get_feature_joint_partition(
            parent.feature_id, sections, include_volumes=True
        )
        if report['status'] == 'unavailable':
            raise ArithmeticError('A plane on a checked interior route is unavailable')
        rows.append((position, by_position, report))
    if capture._state(topo, raw) != state or topo.to_records() != inventory:
        raise ArithmeticError('A trial cut modified the original capture')
    return topo, dict(state=state, inventory=inventory, mouths=original_mouths), rows


def _evaluate(source, box, topo, predictions, core):
    proof = topology_certificate(source)
    solver, openings = _checker(source, topo.dfnd, proof)
    request = VolumeRequest(absolute_nm3=F(1, 10**9))
    candidates, admitted = [], []
    for position, by_position, report in predictions:
        checked = verify_joint(solver, proof, report, openings)
        stations = [tuple(map(F, r['stations_nm'][0])) for r in report['planes']]
        center = central_piece(
            report, {i: by_position[p] for i, p in enumerate(stations)}
        )
        row = dict(
            east_plane_nm=str(position[0]),
            partition_key=report['partition_key'],
            checked_topology=checked,
            part_openings=[g['opening_ids'] for g in report['remaining_components']],
        )
        if center is not None:
            sector = [
                1
                if sum(a * b for a, b in zip(p['normal'], core, strict=True))
                > F(p['offset_nm'])
                else -1
                for p in report['planes']
            ]
            if any(report['parts'][i]['sector'] != sector for i in center['part_ids']):
                raise ArithmeticError('The selected group leaves the core sector')
            target = replace(
                source, domain=Box(box.lower, (position[0], *box.upper[1:]))
            )
            anchors = {'core': core} | {str(n): p for p, n in by_position.items()}
            reference = _measure(target, anchors, request)
            locations = reference['locations']
            outlets = {v['opening'] for name, v in locations.items() if name != 'core'}
            if (
                reference['regions'] != 1
                or reference['openings'] != 4
                or None in outlets
                or len(outlets) != 4
                or not all(
                    v['free'] and v['region'] == locations['core']['region']
                    for v in locations.values()
                )
            ):
                raise ArithmeticError(
                    'The trial box lacks a checked four-window center'
                )
            native = tuple(
                F(puw.get_value(v, to_unit='nm**3')) for v in center['volume_interval']
            )
            expected = tuple(map(F, reference['volume_nm3']))
            common = (max(native[0], expected[0]), min(native[1], expected[1]))
            if common[0] > common[1] or not request.satisfied(*native):
                raise ArithmeticError(
                    'The independent and native center volumes disagree'
                )
            admitted.append(common)
            row.update(
                native_volume_nm3=list(map(str, native)),
                reference_volume_nm3=list(map(str, expected)),
                volume_certificate_sha256=reference['volume_certificate_sha256'],
            )
        candidates.append(row)
    return dict(candidates=candidates, envelope=extent_envelope(admitted))


def replay(case: str, backends: tuple[str, ...]) -> dict:
    """Compare native backends and independently verify the complete candidates."""
    source, paths, necks, box = _inputs(case)
    core, outlet = paths['turned'][0], paths['turned'][-1]
    if not all(
        segment_is_free(source, a, b)
        for path in paths.values()
        for a, b in pairwise(path)
    ):
        raise ArithmeticError('A registered route collides with an expanded atom')
    chord_free = segment_is_free(source, core, outlet)
    if case in ('stepped_outlet', 'stepped_wall') and chord_free:
        raise ArithmeticError(
            'The held-out path passes by a straight center-to-outlet chord'
        )
    topo, source_record, rows = _predictions(source, paths, necks, backends[0])
    for backend in backends[1:]:
        _, record, trial = _predictions(source, paths, necks, backend)
        if source_record != record or [joint._pack(r[2]) for r in rows] != [
            joint._pack(r[2]) for r in trial
        ]:
            raise ArithmeticError('Native clipped supports differ across backends')
    return dict(
        schema='topomt.benchlab.nonaxial-chamber-admission/1',
        case=case,
        model_sha256=source.digest,
        protocol_sha256=PROTOCOL,
        backends=list(backends),
        chord_free=chord_free,
        capture=source_record,
        **({'wall_protocol_sha256': WALL_PROTOCOL} if case == 'stepped_wall' else {}),
        **_evaluate(source, box, topo, rows, core),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=CASES)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), action='append')
    args = parser.parse_args()
    _write(args.output, replay(args.case, tuple(args.backend or ('python', 'rust'))))
