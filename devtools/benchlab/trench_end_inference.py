"""Infer terminal cuts and recess entrances in one-mouth synthetic controls."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import slotted_trench, terminal_recess, trench_recess
from devtools.benchlab import slotted_trench_reference as ref
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.lateral_neck_inference import _interior_station
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.mouth_frame import _rectangular_face
from devtools.benchlab.partly_covered_groove import _face_margin, _grids
from devtools.benchlab.static_morphology_closeout import LINEAGE, _sum_volumes
from devtools.benchlab.well_collar import _overlap
from devtools.benchlab.well_volume_partition import _verified_bounds
from devtools.benchlab.wet_morphology_controls import development_shape
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._radius_lineage import _interval, _radius_cut
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.opening_area import _planar_integrals
from topomt.dfnd.core.section_partition import SectionAtlas
from topomt.dfnd.feature_depth import _parent
from topomt.dfnd.feature_joint_partition import _section_plane

PROTOCOL = 'a16d9df6b4580bf5d7a7c67a6153583a8ce431e4ce4b8b184822a201472227c1'
SHELLS = ('shallow', 'deep', 'boundary')
RADII = (F(3, 32), F(7, 64), F(1, 8))
Point = tuple[F, F, F]
Cut = tuple[int, F, int]


def projection_layers(
    centers: list[Point], near: list[Point], distal: list[Point], axes: tuple[int, ...]
) -> list[Cut]:
    """Generate layer candidates from separated witness projections."""
    candidates: list[Cut] = []
    for axis in axes:
        same = [p[axis] for p in near]
        other = [p[axis] for p in distal]
        for sign in (-1, 1):
            lo = max(sign * p for p in same)
            hi = min(sign * p for p in other)
            layers = sorted({p[axis] for p in centers if lo < sign * p[axis] < hi})
            candidates.extend((axis, layer, sign) for layer in layers)
    return candidates


def shell_ends(model: Model, axes: tuple[int, int]) -> dict:
    """Infer two end planes from a verified open rectangular sphere shell."""
    if not isinstance(model.domain, Box) or axes != (0, 1):
        return dict(status='unsupported_shell_frame')
    domain = model.domain
    grids = _grids(model)
    if any(
        not any(a.center[i] in (domain.lower[i], domain.upper[i]) for i in (0, 1))
        and a.center[2] != domain.lower[2]
        for a in model.atoms
    ):
        return dict(status='interior_or_roof_atoms')
    extent = [b - a for a, b in zip(domain.lower, domain.upper, strict=True)]
    if extent[0] == extent[1]:
        return dict(status='unresolved_longitudinal_direction')
    along = 0 if extent[0] > extent[1] else 1
    transverse = 1 - along
    bounds = list(zip(domain.lower, domain.upper, strict=True))
    for axis, (lo, hi) in enumerate(bounds):
        dims = [i for i in range(3) if i != axis]
        for edge in (lo, hi) if axis != 2 else (lo,):
            if (
                _face_margin(
                    model,
                    [grids[i] for i in dims],
                    axis,
                    edge,
                    [bounds[i] for i in dims],
                )
                <= 0
            ):
                return dict(status='uncovered_support_wall')
    (radius,) = {a.radius for a in model.atoms}
    expanded = radius + model.probe
    y_center = sum(bounds[transverse]) / 2
    ya, yb = max(
        pairwise(grids[transverse]),
        key=lambda p: (p[1] - p[0], -abs(sum(p) / 2 - y_center)),
    )
    za, zb = max(pairwise(grids[2]), key=lambda p: (p[1] - p[0], p[0]))
    xgap = max(b - a for a, b in pairwise(grids[along])) / 2
    ygap, zgap = (yb - ya) / 2, (zb - za) / 2
    roof_bound = _sqrt(expanded**2 - ygap**2, 12)
    fit_bound = _sqrt(expanded**2 - ygap**2 - zgap**2, 12)
    if not fit_bound.upper < roof_bound.lower < expanded:
        return dict(status='unresolved_terminal_interval')
    delta = (fit_bound.upper + roof_bound.lower) / 2
    beyond_delta = (delta + fit_bound.upper) / 2
    band_delta = (roof_bound.upper + expanded) / 2
    roof, floor = domain.upper[2], domain.lower[2]
    z = (za + zb) / 2
    y = (ya + yb) / 2
    ends = []
    for edge, sign in zip(bounds[along], (-1, 1), strict=True):

        def at(distance, height=z):
            xyz = [F(0), F(0), height]
            xyz[along], xyz[transverse] = edge - sign * distance, y
            return point(xyz)

        station, beyond, band, exit = (
            at(delta),
            at(beyond_delta),
            at(band_delta),
            at(band_delta, roof),
        )
        at_limit = delta**2 + ygap**2 + zgap**2
        if min(_squared(station, a.center) for a in model.atoms) != at_limit or not (
            segment_is_free(model, beyond, band) and segment_is_free(model, band, exit)
        ):
            return dict(status='unverified_terminal_path_or_limit')
        limits = sorted([at(roof_bound.lower)[along], at(fit_bound.upper)[along]])
        ends.append(
            dict(
                axis=along,
                sign=sign,
                offset_nm=str(station[along]),
                offset_bounds_nm=list(map(str, limits)),
                position_nm=list(map(str, station)),
                route_nm=[list(map(str, p)) for p in (beyond, band, exit)],
                terminal_limit_squared_nm2=str(at_limit),
            )
        )
    depth = (
        roof - floor - expanded,
        roof - floor - _sqrt(expanded**2 - xgap**2, 64).lower,
    )
    width = (
        extent[transverse] - 2 * expanded,
        extent[transverse] - 2 * _sqrt(expanded**2 - xgap**2 - zgap**2, 64).lower,
    )
    length = extent[along] - 2 * expanded
    if (
        min(roof - floor - depth[1] / 2, extent[transverse] / 2) <= expanded
        or min(depth) <= 0
    ):
        return dict(status='unverified_middle_course')
    return dict(
        status='measured',
        axis=along,
        strip_length_nm=str(length),
        depth_nm=list(map(str, depth)),
        width_nm=list(map(str, width)),
        shape=development_shape(depth, width, length > width[1]),
        ends=ends,
    )


def _normal(axis: int) -> Point:
    return point([int(i == axis) for i in range(3)])


def _point(values) -> Point:
    return point(list(map(F, values)))


def _reprobe(topo, radius: F):
    data = topo.dfnd
    raw = data.network.get_topography(
        query=data.dfn.query.replace(probe_radius=float(radius)),
        min_size=0,
        backend='python',
        workers=1,
    )
    return _topography_from_dfnd_result(None, data.network, raw)


def _qualify_layer(base, high, model, candidate: Cut) -> dict:
    axis, layer, sign = candidate
    normal = _normal(axis)
    row = dict(axis=axis, offset_nm=str(layer), sign=sign)
    arg = point([layer if i == axis else 0 for i in range(3)])
    return row | _qualify_plane(base, high, model, arg, normal)


def _qualify_plane(base, high, model, arg: Point, normal: Point) -> dict:
    high_plane, _ = _section_plane(high.atlas, arg, normal)
    if high.plane_support(high_plane).pieces:
        return dict(status='bypass_at_larger_probe')
    base_plane, _ = _section_plane(base.atlas, arg, normal)
    polygon = base.plane_polygon(base_plane)
    section = base.plane_support(base_plane)
    if len(section.pieces) != 1:
        return dict(status='base_patch_not_unique')
    (witness,) = section.pieces
    areas, _ = _planar_integrals(base.atlas, polygon, section)
    station = _interior_station(model, base, polygon, section, witness)
    if station is None or areas[witness][0] <= 0:
        return dict(status='base_patch_unresolved')
    return dict(
        status='candidate',
        position_nm=list(map(str, station)),
        area_nm2=list(map(str, areas[witness])),
    )


def _sweep(topo, parent, model, axes):
    data = topo.dfnd
    _, owner = _parent(data, parent)
    source = _radius_cut(data)
    samples_by_radius = []
    for radius in RADII[1:]:
        larger = _reprobe(topo, radius)
        high = _radius_cut(larger.dfnd)
        links = _interval(high, source, data, 'python')
        if not links['regions']['complete'] or not links['openings']['complete']:
            raise ArithmeticError('The sampled radius sweep lost an inclusion witness')
        descendants = {
            r['larger_id']
            for r in links['regions']['links']
            if r['smaller_id'] == owner['id']
        }
        regions = [r for r in high['regions'] if r['id'] in descendants]
        enclosed = [r for r in regions if not r['opening_ids']]
        samples_by_radius.append(
            dict(
                probe_nm=str(radius),
                open_ids=[r['id'] for r in regions if r['opening_ids']],
                enclosed_ids=[r['id'] for r in enclosed],
                result_key=high['result_key'],
            )
        )
        if not enclosed or len(enclosed) == len(regions):
            continue
        graph = larger.dfnd.dfn.region_graph
        samples = {
            r['id']: [_point(graph['nodes'][n]['witness_nm']) for n in r['region_ids']]
            for r in regions
        }
        base_atlas = SectionAtlas(data.network, float(model.probe))
        high_atlas = SectionAtlas(data.network, float(radius))
        attempts = {}
        for room in enclosed:
            rid = room['id']
            other = [p for key, points in samples.items() if key != rid for p in points]
            choices = projection_layers(
                [a.center for a in model.atoms], other, samples[rid], axes
            )
            attempts[rid] = (
                [_qualify_layer(base_atlas, high_atlas, model, c) for c in choices]
                if len(choices) <= 16
                else [dict(status='section_budget', proposed=len(choices))]
            )
        return larger, dict(
            status='localized_descendants',
            probe_nm=str(radius),
            attempts=attempts,
            links=links['regions'],
            samples=samples_by_radius,
        )
    return None, dict(
        status='no_partial_enclosure_in_sample', samples=samples_by_radius
    )


def _partition(topo, parent, cuts):
    report = topo.get_feature_joint_partition(
        parent.feature_id,
        [
            (puw.quantity(list(_point(row['position_nm'])), 'nm'), _normal(row['axis']))
            for row in cuts
        ],
        include_volumes=True,
    )
    if report['status'] != 'separating':
        return dict(status=report['status'])
    parts = report['parts']
    groups = {
        frozenset(g['part_ids']): g['opening_ids']
        for g in report['remaining_components']
    }
    distal = []
    for cut in cuts:
        axis, offset = cut['axis'], F(cut['offset_nm'])
        (i,) = [
            i
            for i, row in enumerate(report['planes'])
            if row['normal'][axis]
            and F(row['offset_nm']) / row['normal'][axis] == offset
        ]
        ids = frozenset(
            k for k, row in parts.items() if row['sector'][i] == cut['sign']
        )
        if not ids or any(parts[k]['opening_ids'] for k in ids):
            return dict(status='unresolved_distal_support')
        distal.append((ids, _sum_volumes([parts[k] for k in sorted(ids)])))
    used = frozenset().union(*(ids for ids, _ in distal))
    if len(used) != sum(len(ids) for ids, _ in distal):
        return dict(status='overlapping_distal_support')
    near = parts.keys() - used
    opening = sorted({i for k in near for i in parts[k]['opening_ids']})
    return dict(
        status='measured',
        opening_ids=opening,
        near_is_separate_component=frozenset(near) in groups,
        distal_are_separate_components=[ids in groups for ids, _ in distal],
        distal_nm3=[list(map(str, volume)) for _, volume in distal],
        total_nm3=list(map(str, _sum_volumes(list(parts.values())))),
    )


def study(case: str) -> dict:
    """Generate the geometric and lineage candidates before reading references."""
    model = (
        ref.fixture(case, RADII[0])
        if case in SHELLS
        else trench_recess.fixture(case, RADII[0])
    )
    topo, raw = terminal_recess._capture(model, 'python')
    state, registry = _state(topo, raw), topo.to_records()
    parents = [f for f in topo.values() if f.feature_type != 'mouth']
    if len(parents) != 1:
        return dict(case=case, base_state=state, status='requires_single_parent')
    (parent,) = parents
    graph, component = _parent(topo.dfnd, parent)
    if len(component['opening_ids']) != 1:
        return dict(case=case, base_state=state, status='requires_single_mouth')
    (opening,) = component['opening_ids']
    frame = _rectangular_face(model, graph, graph['openings'][opening - 1]['patch_ids'])
    if frame is None:
        return dict(case=case, base_state=state, status='unsupported_mouth_frame')
    _, axes, inward = frame
    automatic_end: dict = (
        shell_ends(model, axes)
        if inward == (0, 0, -1)
        else dict(status='unsupported_shell_frame')
    )
    closed, sweep = _sweep(topo, parent, model, axes)
    result = dict(
        case=case,
        model_sha256=model.digest,
        base_state=state,
        parent=parent.feature_id,
        opening_ids=[opening],
        ends=automatic_end,
        sweep=sweep,
    )
    if automatic_end['status'] == 'measured':
        cuts = automatic_end['ends']
        received = _partition(topo, parent, cuts)
        ownership = []
        for row in cuts:
            (sample,) = topo.get_probe_access_profile(
                puw.quantity(list(_point(row['route_nm'][0])), 'nm'), backend='python'
            )['samples']
            ownership.append(
                sample['feature_id'] == parent.feature_id
                and sorted(sample['openings'] or {}) == [opening]
            )
        prior = slotted_trench.read(case)[0]
        result['terminal_partition'] = received
        volume_conserved = False
        if received['status'] == 'measured':
            lo, hi = map(F, received['total_nm3'])
            volume_conserved = _overlap((lo, hi), prior['volume_nm3'])
        result['independent_checks'] = dict(
            frozen_base_matches=state == prior['state'],
            end_witnesses_reach_original_mouth=all(ownership),
            volumes_conserved=volume_conserved,
        )
    if closed is not None and case in LINEAGE:
        accepted = {
            rid: [row for row in attempts if row['status'] == 'candidate']
            for rid, attempts in sweep['attempts'].items()
        }
        if all(len(rows) == 1 for rows in accepted.values()):
            cuts = [rows[0] for rows in accepted.values()]
            received = _partition(topo, parent, cuts)
            result['recess_partition'] = received
            refs = _read(
                terminal_recess.lateral.CASE / f'{case}_radius_lineage_v1.json.gz',
                LINEAGE[case],
            )
            stored_cuts = refs['cuts']
            by_plane = {}
            for name, stored in stored_cuts.items():
                (axis,) = [i for i, n in enumerate(stored['normal']) if F(n)]
                by_plane[axis, F(stored['station_nm'][axis])] = name
            labels = [by_plane.get((c['axis'], F(c['offset_nm']))) for c in cuts]
            result['independent_checks'] = dict(
                frozen_base_matches=state == refs['levels'][0]['state'],
                matched_cut_names=labels,
                separated_interiors_share_one_original_approach=(
                    received['status'] == 'measured'
                    and received['near_is_separate_component']
                    and all(received['distal_are_separate_components'])
                    and received['opening_ids'] == [opening]
                ),
            )
            if received['status'] == 'measured' and all(
                name is not None for name in labels
            ):
                begin = refs['levels'][0]['geometry']['rooms']
                end = refs['levels'][-1]['geometry']
                end_volumes = []
                for rid in accepted:
                    (child,) = [
                        f for f in closed.values() if f.component_id == f'WET-{rid}'
                    ]
                    measure = closed.get_feature_center_volume(child.feature_id)
                    end_volumes.append(_verified_bounds(measure))
                result['closed_nm3'] = [list(map(str, pair)) for pair in end_volumes]
                result['independent_checks'].update(
                    base_recess_volumes_match=all(
                        _overlap((F(lo), F(hi)), begin[n]['volume_nm3'])
                        for n, (lo, hi) in zip(
                            labels, received['distal_nm3'], strict=True
                        )
                    ),
                    closed_recess_volumes_match=all(
                        _overlap(v, end[n]['volume_nm3'])
                        for n, v in zip(labels, end_volumes, strict=True)
                    ),
                )
        else:
            result['recess_partition'] = dict(status='unresolved_or_ambiguous_cuts')
    if state != _state(topo, raw) or registry != topo.to_records():
        raise ArithmeticError('Inference changed the original capture')
    return result


def main() -> None:
    """Replay one control with fresh candidate selection and write a receipt."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=(*SHELLS, 'lateral', 'paired'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh destination')
    protocol = ref.ROOT / 'devguide/DFND/trench_end_inference_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved protocol changed')
    _write(
        args.output,
        dict(
            study(args.case),
            schema='topomt.benchlab.trench-end-inference/1',
            protocol_sha256=PROTOCOL,
        ),
    )


if __name__ == '__main__':
    main()
