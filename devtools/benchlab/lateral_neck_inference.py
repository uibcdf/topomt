"""Infer and verify a lateral neck on the captured trench and bypass controls."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import lateral_recess_transverse as prior
from devtools.benchlab import pass_restriction_reference as bypass_ref
from devtools.benchlab import pass_restrictions, surface_wall_sweep
from devtools.benchlab.boundary_alternatives import compare
from devtools.benchlab.corridor_core import _minus
from devtools.benchlab.corridor_path import _witness
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.inferred_side_roots import _maximum_excursion, area_contenders
from devtools.benchlab.well_collar import _overlap
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._channel_roles import side_piece
from topomt.dfnd.core.opening_area import _planar_integrals
from topomt.dfnd.core.probe_regions import dot
from topomt.dfnd.core.section_partition import SectionAtlas, plane_value
from topomt.dfnd.feature_depth import _parent
from topomt.dfnd.feature_joint_partition import _remaining, _section_plane
from topomt.dfnd.feature_section_partition import _original_locator

Point = tuple[F, F, F]
PROTOCOL = 'e1d17005591a4d936fa2d9a474c095121e507f63498a977b4a932ce3c1b384d5'


def sample_offsets(
    centers: list[Point], normal: Point, origin: Point, extent: F
) -> list[F]:
    """Sample each interior source layer and the gaps between layers."""
    projected = {dot(_minus(p, origin), normal) for p in centers}
    layers = sorted(t for t in projected if 0 < t < extent)
    midpoints = [(a + b) / 2 for a, b in pairwise([F(0), *layers, extent])]
    return sorted(layers + midpoints)


def cut_groups(parts: dict, portals: dict, blocked: list[int]) -> list[dict]:
    """Close named portals before grouping and retain original opening incidence."""
    excluded = set(blocked)
    if not excluded <= portals.keys():
        raise ValueError('The cut must refer to portals of the same arrangement')
    masked = {i: row | {'blocked': i in excluded} for i, row in portals.items()}
    return [
        {key: group[key] for key in ('part_ids', 'opening_ids')}
        for group in _remaining(parts, masked, {})
    ]


def _interior_station(model, geometry, polygon, support, witness):
    atlas = geometry.atlas
    center = point([F(sum(row), len(polygon)) for row in zip(*polygon, strict=True)])
    if all(plane_value(h, (*witness, 1)) < 0 for h in geometry.hull_planes):
        return point(list(map(F, atlas.witnesses_nm(witness))))
    for k in range(1, 33):
        p = point([a + (b - a) / (2**k) for a, b in zip(witness, center, strict=True)])
        nm = point(list(map(F, atlas.witnesses_nm(p))))
        if point_is_free(model, nm) and support.locate_free(p) == witness:
            return nm
    return None


def _scan(
    topo, parent, model: Model, lateral: dict, offsets: list[F]
) -> tuple[dict, dict]:
    data = topo.dfnd
    graph, component = _parent(data, parent)
    geometry = SectionAtlas(data.network, data.dfn.query.probe_radius)
    locate = _original_locator(data, graph, geometry.atlas, backend='python')
    normal, origin = lateral['normal'], lateral['origin']
    norm2 = dot(normal, normal)
    rows: dict[str, list[dict]] = {}
    proposals = {}
    for depth in offsets:
        p = point([v + x * depth / norm2 for v, x in zip(origin, normal, strict=True)])
        plane, _ = _section_plane(geometry.atlas, p, normal)
        polygon = geometry.plane_polygon(plane)
        support = geometry.atlas.polygon(polygon)
        areas, _ = _planar_integrals(geometry.atlas, polygon, support)
        rows[str(depth)] = []
        for i, key in enumerate(support.pieces):
            if locate(key)['component_id'] != component['id']:
                continue
            name = f'{depth}:{i}'
            row = dict(candidate=name, area_nm2=list(map(str, areas[key])))
            rows[str(depth)].append(row)
            station = _interior_station(model, geometry, polygon, support, key)
            if station is None or areas[key][0] <= 0:
                row['status'] = 'unresolved_patch'
            else:
                row['status'] = 'proposed'
                proposals[name] = [(station, normal)]
    return rows, proposals


def _infer(topo, parent, model: Model, course: list[Point]) -> tuple[dict, dict, dict]:
    graph, component = _parent(topo.dfnd, parent)
    course_points = dict(zip(('west', 'middle', 'east'), course, strict=True))
    if not all(segment_is_free(model, a, b) for a, b in pairwise(course)):
        raise ArithmeticError('The measured course must be clear')
    lateral = _maximum_excursion(
        model,
        [_witness(graph['nodes'][i]) for i in component['region_ids']],
        course[0],
        course[-1],
    )
    if lateral['status'] != 'supported':
        return lateral | {'selected': []}, {}, course_points
    targets = {f'distal_{i}': p for i, p in enumerate(lateral['witnesses'])}
    anchors = course_points | targets
    offsets = sample_offsets(
        [a.center for a in model.atoms],
        lateral['normal'],
        lateral['origin'],
        lateral['excursion_nm'],
    )
    result = dict(
        normal=list(map(str, lateral['normal'])),
        origin_nm=list(map(str, lateral['origin'])),
        distal_nm={name: list(map(str, p)) for name, p in targets.items()},
        offsets_nm=list(map(str, offsets)),
        selected=[],
    )
    if len(offsets) > 16:
        return dict(result, status='section_budget'), {}, anchors
    rows, choices = _scan(topo, parent, model, lateral, offsets)
    comparison = compare(
        topo, parent, model, choices, anchors, measure=False, check_reference=False
    )
    by_name = {p['candidate']: p for r in rows.values() for p in r}
    portals = comparison.get('overlay', {}).get('portals', {})
    accepted = {}
    for name, candidate in comparison['candidates'].items():
        decision = side_piece(
            candidate, portals, comparison['opening_ids'], list(targets)
        )
        if decision['status'] == 'admitted':
            course_parts = set(
                candidate['pieces'][candidate['anchors']['middle']]['part_ids']
            )
            if course_parts & set(decision['side_parts']) or any(
                candidate['anchors'][k] != candidate['anchors']['middle']
                for k in course_points
            ):
                decision = dict(status='course_not_preserved')
            else:
                accepted[name] = by_name[name]['area_nm2']
        by_name[name].update(decision=decision, trial=candidate)
    selected = area_contenders(accepted)
    return (
        dict(
            result,
            status={0: 'unresolved', 1: 'selected'}.get(len(selected), 'ambiguous'),
            selected=selected,
            sections=comparison['sections'],
            candidates=rows,
            overlay=comparison.get('overlay'),
        ),
        choices,
        anchors,
    )


def _evaluate(topo, parent, model, prediction, sections, anchors, ref, points):
    neck = ref['slices']['neck']['y_nm']
    known = point(points['neck'])
    base = dict(reference_offset_nm=neck, reference_normal=[0, 1, 0])
    if not prediction['selected']:
        return dict(base, status='no_selected_cut')
    if len(prediction['selected']) > 1:
        return dict(base, status='ambiguous_cut')
    (name,) = prediction['selected']
    [(station, normal)] = sections[name]
    evaluation = compare(
        topo,
        parent,
        model,
        {name: sections[name]},
        anchors | {'recess': points['recess']},
        measure=True,
        check_reference=False,
    )
    winner = evaluation['candidates'][name]
    distal = [g for g in winner['pieces'] if not g['opening_ids']]
    if len(distal) != 1 or len(winner['pieces']) != 2:
        raise ArithmeticError('The selected partition changed when measured alone')
    (side,) = distal
    near = next(g for g in winner['pieces'] if g['opening_ids'])
    # Reporting an interior position on one side is meaningful only if the
    # clearance proof covers the whole rectangular prism on that same side.
    distances = [
        dot(_minus(p, station), normal)
        for p in product(
            *zip(prior.course_prism().lower, prior.course_prism().upper, strict=True)
        )
    ]
    complete_prism = all(x < 0 for x in distances) and prior.prism_margin(model) > 0
    distal_bounds = side['volume']
    complete = [str(sum(F(g['volume'][i]) for g in winner['pieces'])) for i in (0, 1)]
    area = next(
        p['area_nm2']
        for row in prediction['candidates'].values()
        for p in row
        if p['candidate'] == name
    )
    same = not normal[0] and not normal[2] and dot(_minus(known, station), normal) == 0
    recess_found = winner['anchors']['recess'] == winner['pieces'].index(side)
    expected_area = prior.lateral.area(model.probe, 'neck')
    full = ref['full']
    by_region = {row['id']: row['volume_nm3'] for row in full['components']}
    expected_parent_volume = by_region[full['locations']['middle']['region']]
    distal_reference = ref['slices']['neck'].get('distal')
    expected_distal_volume = (
        distal_reference['volume_nm3']
        if distal_reference is not None
        else by_region[full['locations']['recess']['region']]
    )
    return dict(
        base,
        status='measured',
        section=evaluation['overlay']['planes'][0],
        same_reference_plane=same,
        area_nm2=area,
        matches_reference_area=_overlap(
            tuple(map(F, area)), [str(expected_area.lower), str(expected_area.upper)]
        ),
        recess_witness_retained=recess_found,
        whole_prism_retained=complete_prism,
        distal_volume_nm3=distal_bounds,
        near_volume_nm3=near['volume'],
        matches_reference_distal_volume=_overlap(
            tuple(map(F, distal_bounds)), expected_distal_volume
        ),
        matches_total_volume=_overlap(tuple(map(F, complete)), expected_parent_volume),
        original_openings=near['opening_ids'],
        distal_openings=side['opening_ids'],
    )


def lateral_study(probe: F) -> dict:
    """Infer from the original course and qualify against the reserved recess."""
    model = prior.fixture('lateral', probe)
    points = prior.lateral.positions()
    course = [points[n] for n in ('west', 'middle', 'east')]
    topo, raw = prior.terminal._capture(model, 'python')
    state, registry = prior._state(topo, raw), topo.to_records()
    parent = next(f for f in topo.values() if f.feature_type == 'pocket')
    prediction, choices, anchors = _infer(topo, parent, model, course)
    ref = prior.lateral.read(probe)
    saved = prior.terminal.receipt(probe, case='lateral')
    if state != saved['state']:
        raise ArithmeticError('The strict native capture changed')
    public = prior._registered(topo, saved, ref, model, points)
    cut = _evaluate(topo, parent, model, prediction, choices, anchors, ref, points)
    if public['positions']['neck']['fit'] == 'contact':
        neck = prior._near_neck(topo, model, saved, ref, points)
        rid = public['positions']['recess']['feature_id']
        evidence = dict(
            status='already_separate',
            neck=neck['status'],
            recess_id=rid,
            recess_type=public['families'][rid],
            recess_access=public['positions']['recess']['access'],
            volumes={
                r['feature_id']: r['volume_nm3'] for r in public['roots'].values()
            },
            mouth=saved['mouth'],
            residual_cut=cut,
        )
    else:
        evidence = cut
    if prior._state(topo, raw) != state or topo.to_records() != registry:
        raise ArithmeticError('The neck query changed the original capture')
    return dict(
        case='lateral',
        probe_nm=str(probe),
        model_sha256=model.digest,
        state=state,
        parent=parent.feature_id,
        mouth=saved['mouth'],
        reference_sha256=prior.lateral.DIGESTS[probe],
        prediction=prediction,
        evidence=evidence,
    )


def bypass_study() -> dict:
    """Reject the virtual lower divider and test both open sides of a full cut."""
    model, _, _ = surface_wall_sweep.fixture('symmetric')
    topo, raw = prior.terminal._capture(model, 'python')
    state, registry = prior._state(topo, raw), topo.to_records()
    archived = pass_restrictions.receipt('symmetric')
    if state != archived['state']:
        raise ArithmeticError('The bypass control changed its strict native capture')
    ref = bypass_ref.read('symmetric')
    cap = bypass_ref.HEIGHTS[-1]
    paths = bypass_ref.paths('symmetric')
    witnessed = bypass_ref.check_routes(model, paths)
    vertical, horizontal = (1, 0, 0), (0, 0, 1)
    parent = next(f for f in topo.values() if f.feature_type == 'pocket')
    stations = [
        (puw.quantity(list(map(F, ref['routes'][name]['crossing_nm'])), 'nm'), vertical)
        for name in ('north', 'south', 'upper')
    ] + [
        (puw.quantity([x, F(0), cap], 'nm'), horizontal)
        for x in (-bypass_ref.UNIT, bypass_ref.UNIT)
    ]
    overlay = topo.get_feature_joint_partition(parent.feature_id, stations)
    divider, ceiling = [
        next(i for i, row in enumerate(overlay['planes']) if row['normal'][axis] > 0)
        for axis in (0, 2)
    ]
    parts, portals = overlay['parts'], overlay['portals']
    divider_ids = [i for i, p in portals.items() if p['plane_id'] == divider]
    low = [
        i
        for i in divider_ids
        if all(parts[j]['sector'][ceiling] == -1 for j in portals[i]['part_ids'])
    ]
    if len(low) != 2 or len(divider_ids) != 3:
        raise ArithmeticError('The independently known crossing inventory changed')
    cases = {
        name: dict(blocked=ids, pieces=cut_groups(parts, portals, ids))
        for name, ids in (
            ('first_low', low[:1]),
            ('second_low', low[1:]),
            ('both_low', low),
            ('entire_divider', divider_ids),
        )
    }
    if (
        any(
            len(cases[k]['pieces']) != 1
            for k in ('first_low', 'second_low', 'both_low')
        )
        or len(cases['entire_divider']['pieces']) != 2
    ):
        raise ArithmeticError(
            'The recovered bypass does not match the independent geometry'
        )
    opening = archived['opening']
    if any(
        g['opening_ids'] != [opening] for row in cases.values() for g in row['pieces']
    ):
        raise ArithmeticError('The cut changed original exterior access')
    if state != prior._state(topo, raw) or registry != topo.to_records():
        raise ArithmeticError('The bypass trial changed the original capture')
    return dict(
        case='symmetric',
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        state=state,
        parent=parent.feature_id,
        original_opening=opening,
        cap_nm=str(cap),
        mouth=archived['mouth'],
        reference_sha256=bypass_ref.DIGESTS['symmetric'],
        upper_path=witnessed['upper'],
        planes=overlay['planes'],
        parts={
            i: {k: row[k] for k in ('sector', 'witness_nm', 'opening_ids')}
            for i, row in parts.items()
        },
        portals={
            i: {k: row[k] for k in ('plane_id', 'witness_nm', 'part_ids')}
            for i, row in portals.items()
        },
        trials=cases,
    )


def main() -> None:
    """Run one bounded study and write a new reproducible receipt."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('12', '14', '16', 'bypass'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    protocol = prior.ROOT / 'devguide/DFND/lateral_neck_inference_protocol.md'
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved neck inference protocol changed')
    result = (
        bypass_study()
        if args.case == 'bypass'
        else lateral_study(prior.RADII[int(args.case)])
    )
    _write(
        args.output,
        dict(
            result, protocol_sha256=PROTOCOL, schema='topomt.benchlab.neck-inference/1'
        ),
    )


if __name__ == '__main__':
    main()
