"""Certify the swept support of course transfers at folds and below a roof."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import partly_covered_groove as roof
from devtools.benchlab.bent_course_recovery import _receive
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, STUDIES, read_reference
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_wet_shape import DOWN, UP, ZERO, _width, wall_band
from devtools.benchlab.open_depression_depth import _event
from devtools.benchlab.wall_extent import _union
from devtools.benchlab.wall_rays import along
from devtools.benchlab.well_collar import build_network
from devtools.benchlab.wet_support_selection import _record_route, paired_run_bounds
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._channel_geometry import squared
from topomt.dfnd.core.probe_regions import cross, dot, sub

Point = tuple[F, F, F]
ROOT = STUDIES / 'wet_morphology_controls'
FRAMES = STUDIES / 'edge_cavity' / 'folded_mouth_frames_v1.json.gz'
INSETS = ROOT / 'support_selection_v1.json.gz'
GROOVES = roof.CASE / 'interior_course_v1.json.gz'


def triangle_distance2(p: Point, a: Point, b: Point, c: Point) -> F:
    """Find the exact squared distance to a closed triangle or its degenerate sides."""
    ab, ac, delta = sub(b, a), sub(c, a), sub(p, a)
    aa, ab_ac, cc = dot(ab, ab), dot(ab, ac), dot(ac, ac)
    determinant = aa * cc - ab_ac**2
    if determinant:
        u, v = dot(ab, delta), dot(ac, delta)
        s = (u * cc - v * ab_ac) / determinant
        t = (v * aa - u * ab_ac) / determinant
        if s >= 0 and t >= 0 and s + t <= 1:
            return dot(delta, delta) - s * u - t * v
    return min(
        squared(p, u if u == v else _closest(p, u, v))
        for u, v in ((a, b), (b, c), (c, a))
    )


def swept_margin(
    model: Model, a: Point, b: Point, c: Point, d: Point
) -> tuple[F, list[int]]:
    """Bound squared clearance over the full sweep of two parallel oriented edges."""
    first, last = sub(b, a), sub(d, c)
    if any(cross(first, last)) or dot(first, last) <= 0:
        raise ValueError('Expected parallel edges with the same orientation')
    bounds = [(min(xs), max(xs)) for xs in zip(a, b, c, d, strict=True)]
    margin = None
    blockers = []
    for atom in model.atoms:
        r2 = (atom.radius + model.probe) ** 2
        power = (
            sum(
                max(lo - x, F(0), x - hi) ** 2
                for x, (lo, hi) in zip(atom.center, bounds, strict=True)
            )
            - r2
        )
        if power <= 0:
            power = (
                min(
                    triangle_distance2(atom.center, a, b, d),
                    triangle_distance2(atom.center, a, d, c),
                )
                - r2
            )
            if power <= 0:
                blockers.append(atom.source_id)
        margin = power if margin is None else min(margin, power)
    if margin is None:
        raise ValueError('Expected a nonempty atom model')
    return margin, blockers


def _traces(model: Model, a: Point, b: Point, c: Point, d: Point) -> list[dict]:
    axis, target = sub(b, a), sub(d, c)
    r2 = [(atom, (atom.radius + model.probe) ** 2) for atom in model.atoms]

    def split(lo: F, hi: F, remaining: int) -> list[dict]:
        start, stop = (point(along(a, axis, x)) for x in (lo, hi))
        moved, moved_end = (point(along(c, target, x)) for x in (lo, hi))
        inside = all(contains(model.domain, p) for p in (start, stop, moved, moved_end))
        margin, blockers = swept_margin(model, start, stop, moved, moved_end)
        if inside and margin > 0:
            status = 'clear'
        elif any(
            atom.source_id in blockers
            and max(squared(atom.center, p) for p in (moved, moved_end)) <= radius
            for atom, radius in r2
        ):
            status = 'target_blocked'
        elif remaining and squared(start, stop) > (model.probe / 8) ** 2:
            middle = (lo + hi) / 2
            return split(lo, middle, remaining - 1) + split(middle, hi, remaining - 1)
        else:
            status = 'unresolved'
        return [
            dict(
                parameters=list(map(str, (lo, hi))),
                status=status,
                blocker_atoms=blockers,
                squared_margin_lower_nm2=str(margin),
            )
        ]

    return split(F(0), F(1), 6)


def _route(points: list) -> list[Point]:
    return [point(list(map(F, xyz))) for xyz in points]


def _record_layer(
    model: Model, topo, parent: str, trace: list[Point], target: list[Point]
) -> dict:
    lengths = []
    runs: list[tuple[F, list[Point]]] = []
    carry: list[Point] = []
    current = F(0)
    records = []
    for (a, b), (c, d) in zip(pairwise(trace), pairwise(target), strict=True):
        length = _sqrt(squared(a, b), 64)
        subspans = _traces(model, a, b, c, d)
        certified = []
        for row in subspans:
            lo, hi = map(F, row['parameters'])
            if row['status'] != 'clear':
                if carry:
                    runs.append((current, carry))
                    current, carry = F(0), []
                continue
            certified.append((lo, hi))
            p, q = (point(along(c, sub(d, c), x)) for x in (lo, hi))
            if not carry:
                carry = [p]
            carry.append(q)
            current += length.lower * (hi - lo)
        lengths.append((length, _union(certified)))
        records.append(subspans)
    if carry:
        runs.append((current, carry))
    longest = (
        _record_route(topo, parent, max(runs, key=lambda r: r[0])[1]) if runs else None
    )
    coverage = [
        paired_run_bounds(
            [(getattr(length, part), intervals) for length, intervals in lengths]
        )
        for part in ('lower', 'upper')
    ]
    return dict(
        course_length_nm=[
            str(sum(getattr(length, p) for length, _ in lengths))
            for p in ('lower', 'upper')
        ],
        clear_length_nm=[str(total) for total, _ in coverage],
        longest_clear_nm=[str(longest) for _, longest in coverage],
        longest_public_route=longest,
        edges=records,
    )


def _binding(model: Model, original: dict):
    topo, data, _, component, _ = _receive(build_network(model), model)
    (opening,) = component['opening_ids']
    (parent,) = [p.feature_id for p in topo.values() if p.feature_type == 'pocket']
    if (
        model.digest != original['model_sha256']
        or data.dfn.parameters['result_key'] != original['result_key']
    ):
        raise ArithmeticError('The receiving capture differs from the frozen course')
    mouth = topo.get_feature_depth_profile(parent)['openings'][opening]['mouth_id']
    return (
        topo,
        dict(
            result_key=original['result_key'],
            parent=parent,
            mouth=mouth,
            opening=opening,
        ),
        opening,
    )


def _strings(bounds) -> list[str] | None:
    return list(map(str, bounds)) if bounds is not None else None


def _corner_sections(
    model: Model,
    surface: list[Point],
    target: list[Point],
    planes: list[tuple],
    edges: list[list[dict]],
) -> list[dict]:
    sections = []
    for i, ((a, b), (c, d)) in enumerate(
        zip(pairwise(surface), pairwise(target), strict=True)
    ):
        parameters = [row['parameters'] for row in edges[i] if row['status'] == 'clear']
        clear = _union((F(lo), F(hi)) for lo, hi in parameters)
        for plane_id, plane in enumerate(planes):
            if dot(plane[:3], a) != plane[3] or dot(plane[:3], b) != plane[3]:
                continue
            n = point(plane[:3])
            norm = _sqrt(dot(n, n), 64)
            depth = plane[3] - dot(n, c)
            inward = point([-x for x in n])
            side = point(cross(n, sub(d, c)))
            for lo, hi in clear:
                s, t = (point(along(a, sub(b, a), q)) for q in (lo, hi))
                u, v = (point(along(c, sub(d, c), q)) for q in (lo, hi))
                sections.append(
                    dict(
                        edge=i,
                        plane=plane_id,
                        parameters=[str(lo), str(hi)],
                        inset_depth_nm=list(
                            map(str, (depth / norm.upper, depth / norm.lower))
                        ),
                        entry_depth_nm=_strings(wall_band(model, s, t, ZERO, inward)),
                        width_at_inset_nm=_strings(_width(model, u, v, ZERO, side)),
                    )
                )
    return sections


def _corner(reference: dict, profile: dict, chart: dict, prior: dict) -> dict:
    model = catalog_hull_model(PDBS['edge_cavity'], reference, profile)
    topo, binding, _ = _binding(model, prior)
    vertices = model.domain.vertices
    center = point([sum(xs) / len(xs) for xs in zip(*vertices, strict=True)])
    initial = F(prior['inset_fraction'])
    surface = [
        point(along(center, sub(p, center), 1 / (1 - initial)))
        for p in _route(prior['path_nm'])
    ]
    planes = [tuple(map(F, item['plane'])) for item in chart['planes']]
    transfers = []
    for fraction in (initial, F(1, 128), F(1, 64), F(1, 32), F(1, 8)):
        target = [point(along(p, sub(center, p), fraction)) for p in surface]
        result = _record_layer(model, topo, binding['parent'], surface, target)
        folds = []
        for fold in chart['folds']:
            a, b = _route(fold['path_nm'])
            c, d = (point(along(p, sub(center, p), fraction)) for p in (a, b))
            margin, hits = swept_margin(model, a, b, c, d)
            if not all(contains(model.domain, p) for p in (a, b, c, d)):
                raise ArithmeticError('An inset fold chord left its convex hull')
            checked = (
                _record_route(topo, binding['parent'], [c, d]) if margin > 0 else None
            )
            folds.append(
                dict(
                    edge_atoms=fold['edge_atoms'],
                    margin_nm2=str(margin),
                    blockers=hits,
                    route=checked,
                )
            )
        sections = _corner_sections(model, surface, target, planes, result['edges'])
        normal_comparison = None
        if len(planes) == 1:
            (plane,) = planes
            n = point(plane[:3])
            distance = (dot(n, center) - plane[3]) * fraction / dot(n, n)
            normal_target = [point(along(p, n, distance)) for p in surface]
            normal_comparison = _record_layer(
                model, topo, binding['parent'], surface, normal_target
            )
        transfers.append(
            dict(
                fraction=str(fraction),
                folds=folds,
                sections=sections,
                normal_comparison=normal_comparison,
                **result,
            )
        )
    return dict(
        probe_nm=str(model.probe), planes=len(planes), **binding, transfers=transfers
    )


def _measure_station(model: Model, station: Point, tangent: tuple) -> dict:
    return dict(
        direct_up=_event(model, station, UP)['kind'] == 'hull',
        inward_floor_nm=_strings(wall_band(model, station, station, ZERO, DOWN)),
        upward_wall_nm=_strings(wall_band(model, station, station, ZERO, UP)),
        transverse_width_nm=_strings(
            _width(model, station, station, ZERO, point(cross(UP, tangent)))
        ),
    )


def _detour(
    model: Model,
    topo,
    parent: str,
    opening: int,
    trace: list[Point],
    old_exit: list[Point],
    station: Point,
    dz: F,
    open_control: Model | None,
) -> dict:
    _, i, near = min(
        (squared(station, p), i, p)
        for i, (a, b) in enumerate(pairwise(trace))
        for p in (point(_closest(station, a, b)),)
    )
    moved = point(along(near, UP, dz))
    tangent = sub(trace[i + 1], trace[i])
    clear_without_roof = (
        segment_is_free(open_control, near, moved) if open_control is not None else None
    )
    control = {}
    if open_control is not None:
        control = dict(
            matched_open_transfer=clear_without_roof,
            matched_open_measurements=(
                _measure_station(open_control, moved, tangent)
                if clear_without_roof
                else None
            ),
        )
    if not segment_is_free(model, near, moved):
        return dict(status='station_transfer_blocked', **control)
    if clear_without_roof is False:
        raise ArithmeticError(
            'Removing roof atoms blocked a certified vertical transfer'
        )
    if old_exit[0] != trace[0]:
        raise ArithmeticError('The original detour is detached from its course')
    route = [moved, near, *reversed(trace[1 : i + 1]), *old_exit]
    route = [route[0], *(b for a, b in pairwise(route) if a != b)]
    if not all(segment_is_free(model, a, b) for a, b in pairwise(route)):
        raise ArithmeticError(
            'The certified station does not reach its original detour'
        )
    report = topo.get_feature_route_clearance(parent, puw.quantity(route, 'nm'))
    if report['status'] != 'measured' or report['endpoint_opening_ids'] != [
        [],
        [opening],
    ]:
        raise ArithmeticError('The public route did not end at the original mouth')
    return dict(
        status='measured',
        endpoint_opening=opening,
        station_nm=list(map(str, moved)),
        detour_nm=[list(map(str, p)) for p in route],
        **_measure_station(model, moved, tangent),
        **control,
    )


def _groove(name: str, model: Model, prior: dict, open_control: Model | None) -> dict:
    model = replace(model, probe=F(prior['probe_nm']))
    if open_control is not None:
        open_control = replace(open_control, probe=model.probe)
    topo, identity, opening = _binding(model, prior)
    if prior['mouth_route']['opening'] != opening:
        raise ArithmeticError('The covered control lost its original opening')
    trace = _route(prior['course']['points_nm'])
    old_exit = _route(prior['mouth_route']['route_nm'])
    (station,) = _route([prior['control']['station_nm']])
    transfers = []
    for scale in (F(-1, 4), F(-1, 16), F(-1, 32), F(1, 32), F(1, 16), F(1, 4)):
        dz = scale * model.probe
        target = [point(along(p, UP, dz)) for p in trace]
        result = _record_layer(model, topo, identity['parent'], trace, target)
        transfers.append(
            dict(
                scale=str(scale),
                shift_nm=str(dz),
                exit=_detour(
                    model,
                    topo,
                    identity['parent'],
                    opening,
                    trace,
                    old_exit,
                    station,
                    dz,
                    open_control,
                ),
                **result,
            )
        )
    return dict(case=name, probe_nm=str(model.probe), transfers=transfers, **identity)


def _read(path: Path) -> dict:
    with gzip.open(path, 'rt') as handle:
        return json.load(handle)


def study() -> dict:
    """Replay the original charts and matched open and partially covered trench."""
    reference = read_reference('edge_cavity')
    groove = _read(GROOVES)
    opened, covered = roof.fixture()
    return dict(
        schema='topomt.benchlab.folded-course-transfer/1',
        source_sha256={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (FRAMES, INSETS, GROOVES)
        },
        corner=[
            _corner(reference, profile, chart, prior)
            for profile, chart, prior in zip(
                reference['profiles'],
                _read(FRAMES)['profiles'],
                _read(INSETS)['corner'],
                strict=True,
            )
        ],
        grooves=[
            _groove(name, model, prior, control)
            for name, model, control in (
                ('open', opened, None),
                ('covered', covered, opened),
            )
            for prior in groove[name]
        ],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
