"""Compare local closure evidence on a shared open-probe chamber partition."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.chamber_arm_reference import H
from devtools.benchlab.chamber_boundary_area import area_bounds
from devtools.benchlab.chamber_boundary_sections import DIRECTIONS, _radius_bracket
from devtools.benchlab.chamber_closure_order import _contact
from devtools.benchlab.chamber_minimum_refinement import Interval
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multiarm_chamber import (
    CASE,
    _axis_point,
    _config,
    _plane,
    reserve,
)
from devtools.benchlab.tetrahedron_connectivity import Point
from devtools.benchlab.two_chamber_tube import read_input, reference_model
from devtools.benchlab.window_partition import (
    _adjacency,
    _chamber_cut,
    _clipped,
    subdivide,
)
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from devtools.reference_validator.volume_request import VolumeRequest
from topomt.dfnd._component_graph import _partition

PROTOCOL = '1f51fb4f3f6cdb12a268e0fd2651c5197b32a8f4adec76e6c9a837c26985b39c'
PARENTS = {
    'wide': '698e40ee96e50e5c014eea84c00236cab8ef18a17da0f593ffbe502a22e9726d',
    'tight': '5867c147d60c08da60cacbd3992630c19ba13f158a095bcbe6be5f682fcdc56e',
}
BUDGET = VolumeRequest(absolute_nm3=Fraction(1, 10**9))


def _verify_protocol() -> None:
    if (
        sha256((CASE / 'local_windows_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The local window protocol has changed')


def _undominated(candidates: list[tuple[int, ...]], strengths: list[list]) -> list:
    def dominates(left: tuple[int, ...], right: tuple[int, ...]) -> bool:
        comparisons = [
            (row[a][0] > row[b][1])
            for a, b, row in zip(left, right, strengths, strict=True)
            if a != b
        ]
        return bool(comparisons) and all(comparisons)

    return [v for v in candidates if not any(dominates(u, v) for u in candidates)]


def _sleeve(axis: int, a: Fraction, b: Fraction) -> Box:
    lo, hi = ([-H / 2] * 3, [H / 2] * 3)
    lo[axis], hi[axis] = min(a, b), max(a, b)
    return Box(point(lo), point(hi))


def _span(source: Model, box: Box, anchor: Point) -> dict:
    row = _measure(_clipped(source, box), {'span': anchor}, BUDGET)
    loc = row['locations']['span']
    selected = next(
        (r['volume_nm3'] for r in row['components'] if r['id'] == loc['region']), None
    )
    return dict(
        witness_fits=loc['free'],
        volume_nm3=selected,
        all_free_volume_nm3=row['volume_nm3'],
        topology_sha256=row['topology_sha256'],
        volume_certificate_sha256=row['volume_certificate_sha256'],
    )


def _connection_lower(
    source: Model, axis: int, a: Point, b: Point, bound: Fraction
) -> tuple[Fraction | None, str]:
    cut = replace(source, probe=bound)
    if segment_is_free(cut, a, b):
        return bound, 'straight'
    if point_is_free(cut, a) and point_is_free(cut, b):
        check = _measure(
            _clipped(cut, _sleeve(axis, a[axis], b[axis])), {'a': a, 'b': b}
        )
        ids = {v['region'] for v in check['locations'].values()}
        if len(ids) == 1 and None not in ids:
            return bound, 'clipped_path'
    support = _contact(source, a, b)
    return (support[0], 'straight') if support else (None, 'unresolved')


def _arm(
    source: Model, box: Box, name: str, intervals: list[Interval], anchors: dict
) -> list:
    axis, sign = DIRECTIONS[name]
    values = [sign * (a + b) / 2 for a, b in intervals]
    points = [
        anchors['center'],
        *(anchors[f'{name}_{i}'] for i in range(1, len(values) + 1)),
    ]
    ends = [Fraction(), *values, anchors[f'{name}_mouth'][axis]]
    boxes = [_sleeve(axis, a, b) for a, b in pairwise(ends)]
    open_spans = [
        _span(source, slab, anchor) for slab, anchor in zip(boxes, points, strict=True)
    ]
    means = [
        tuple(Fraction(v) / abs(b - a) for v in row['volume_nm3'])
        if row['volume_nm3']
        else None
        for row, (a, b) in zip(open_spans, pairwise(ends), strict=True)
    ]
    evidence: list[dict] = []
    for i, x in enumerate(values):
        section = _plane(box, axis, x)
        bracket = _radius_bracket(source, section)
        if bracket is None:
            evidence.append(dict(station_nm=str(abs(x)), status='unresolved_plane'))
            continue
        lo, hi = bracket
        path_lo, path = _connection_lower(source, axis, points[i], points[i + 1], lo)
        upper = replace(source, probe=hi)
        spans = [
            _span(upper, slab, p)
            for slab, p in zip(boxes[i : i + 2], points[i : i + 2], strict=True)
        ]
        area = area_bounds(source, _plane(boxes[i], axis, x))
        inner, outer = means[i : i + 2]
        qualified = (
            path_lo is not None
            and all(v['volume_nm3'] and Fraction(v['volume_nm3'][0]) > 0 for v in spans)
            and inner is not None
            and outer is not None
            and area[1] < min(inner[0], outer[0])
            and inner[0] > outer[1]
        )
        drop = (
            [str(1 - outer[1] / inner[0]), str(1 - outer[0] / inner[1])]
            if qualified and inner and outer
            else None
        )
        evidence.append(
            dict(
                station_nm=str(abs(x)),
                station_interval_nm=list(map(str, intervals[i])),
                plane_closure_nm=list(map(str, bracket)),
                communication_lower_nm=str(path_lo) if path_lo is not None else None,
                path_witness=path,
                open_section_area_nm2=list(map(str, area)),
                open_spans=open_spans[i : i + 2],
                open_mean_area_nm2=[
                    list(map(str, v)) if v else None for v in (inner, outer)
                ],
                covered_spans=spans,
                qualified=qualified,
                drop=drop,
            )
        )
    return evidence


def predict(variant: str) -> dict:
    """Rank candidate combinations without loading the registered windows."""
    _verify_protocol()
    prefix = 'tight_' if variant == 'tight' else ''
    source = reserve(tighter_north=bool(prefix))
    box = source.domain
    if not isinstance(box, Box):
        raise ValueError('The chamber needs the registered box hull')
    parent = _read(CASE / f'{prefix}predictions_v1.json.gz', PARENTS[variant])
    if parent['model_sha256'] != source.digest:
        raise ValueError('The open geometry and frozen scan do not match')
    anchors = {
        k: point(list(map(Fraction, p))) for k, p in parent['anchors_nm'].items()
    }
    intervals = {
        k: [(Fraction(a), Fraction(b)) for a, b in parent['intervals_nm'][k]]
        for k in DIRECTIONS
    }
    stations = {
        name: [sign * (a + b) / 2 for a, b in intervals[name]]
        for name, (_, sign) in DIRECTIONS.items()
    }
    axes = [
        sorted(
            {
                box.lower[i],
                box.upper[i],
                *(
                    p
                    for name, (axis, _) in DIRECTIONS.items()
                    if axis == i
                    for p in stations[name]
                ),
            }
        )
        for i in range(3)
    ]
    extent = subdivide(
        source,
        axes,
        {
            key: value
            for key, value in anchors.items()
            if key == 'center' or key.endswith('_mouth')
        },
    )
    rows = {
        name: _arm(source, box, name, bounds, anchors)
        for name, bounds in intervals.items()
    }
    combinations = []
    qualified = []
    order = list(DIRECTIONS)
    strengths = [
        [
            tuple(map(Fraction, r['drop'])) if r.get('qualified') else None
            for r in rows[name]
        ]
        for name in order
    ]
    for ids in product(*(range(len(rows[name])) for name in order)):
        bounds = [(0, len(axis) - 1) for axis in axes]
        for name, i in zip(order, ids, strict=True):
            axis, sign = DIRECTIONS[name]
            value = axes[axis].index(stations[name][i])
            low, high = bounds[axis]
            bounds[axis] = (low, value) if sign > 0 else (value, high)
        result = _chamber_cut(extent, bounds, DIRECTIONS)
        combinations.append(dict(candidates=list(ids), **result))
        if result['valid'] and all(
            r[i] is not None for r, i in zip(strengths, ids, strict=True)
        ):
            qualified.append(ids)
    remaining = _undominated(qualified, strengths)
    return dict(
        schema='topomt.benchlab.local-chamber-windows/1',
        protocol_sha256=PROTOCOL,
        model_sha256=source.digest,
        variant=variant,
        arm_order=order,
        candidates=rows,
        partition=extent,
        combinations=combinations,
        qualified=qualified,
        preferred=remaining,
    )


def transfer() -> dict:
    """Run the same spatial separator on the withheld two-chamber tube."""
    _verify_protocol()
    source = reference_model(float(Fraction(55, 256)))
    box = source.domain
    if not isinstance(box, Box):
        raise ValueError('The transfer requires two axial hull mouths')
    axis = [box.lower[0] + i * Fraction(1, 16) for i in range(17)]
    values = [_radius_bracket(source, _plane(box, 0, x)) for x in axis]
    if not all(v is not None for v in values):
        raise ValueError('The tube station cut range did not bracket every section')
    brackets = [v for v in values if v is not None]
    minima = [
        i
        for i in range(1, len(axis) - 1)
        if brackets[i][1] < min(brackets[i - 1][0], brackets[i + 1][0])
    ]
    if len(minima) != 1:
        return dict(
            status='unresolved_station',
            protocol_sha256=PROTOCOL,
            candidates=[str(axis[i]) for i in minima],
        )
    index = minima[0]
    left = max(range(index), key=lambda i: brackets[i][0])
    right = max(range(index + 1, len(axis)), key=lambda i: brackets[i][0])
    anchors = {
        n: _axis_point(0, axis[i])
        for n, i in (
            ('west_mouth', 0),
            ('east_mouth', len(axis) - 1),
            ('left', left),
            ('right', right),
        )
    }
    plane = axis[index]
    axes = [[axis[0], plane, axis[-1]]] + [[box.lower[i], box.upper[i]] for i in (1, 2)]
    graph = subdivide(source, axes, anchors)
    edges = [e for e in graph['edges'] if e[2:] != (0, 1)]
    adj = _adjacency(len(graph['nodes']), edges)
    pieces = _partition(adj, adj)
    owners = {n: k for k, nodes in enumerate(pieces) for n in nodes}
    received = {name: owners[i] for name, i in graph['anchors'].items()}
    cut = replace(source, probe=brackets[index][1])
    reference = _measure(cut, anchors)
    locs = {
        name: location['region'] for name, location in reference['locations'].items()
    }
    return dict(
        status='measured',
        protocol_sha256=PROTOCOL,
        station_nm=str(plane),
        closure_radius_nm=list(map(str, brackets[index])),
        anchors_nm={k: list(map(str, p)) for k, p in anchors.items()},
        partition=graph,
        after_cut=received,
        checked_after_cover=reference,
        covered_cut_locations=locs,
    )


def score(paths: list[Path]) -> dict:
    """Score already completed predictions against the registered references."""
    targets = {
        name: Fraction(r) for name, r in _config()['window_locations_nm'].items()
    }
    rows = {}
    for path in paths:
        raw = path.read_bytes()
        value = json.loads(gzip.decompress(raw))
        if value.get('protocol_sha256') != PROTOCOL:
            raise ValueError('The scorer requires results from the frozen protocol')
        if 'variant' not in value:
            known = read_input()
            # The registered throat bisects the two chamber witnesses.
            target = sum(Fraction(p[0]) for p in known['chamber_anchors'].values()) / 2
            rows['tube'] = dict(
                prediction_sha256=sha256(raw).hexdigest(),
                registered_throat_nm=str(target),
                matched=value.get('station_nm') == str(target),
                status=value['status'],
            )
            continue
        order = value['arm_order']
        candidates = value['candidates']

        def match(choices: list[int]) -> int:
            count = 0
            for arm, i in zip(order, choices, strict=True):
                lo, hi = map(Fraction, candidates[arm][i]['station_interval_nm'])
                count += lo <= targets[arm] <= hi
            return count

        valid = [r['candidates'] for r in value['combinations'] if r['valid']]
        rows[value['variant']] = dict(
            prediction_sha256=sha256(raw).hexdigest(),
            geometrically_valid=len(valid),
            valid_match=[match(p) for p in valid],
            qualified_match=[match(p) for p in value['qualified']],
            preferred_match=[match(p) for p in value['preferred']],
        )
    if set(rows) != {'wide', 'tight', 'tube'}:
        raise ValueError('The scorer requires both variants and the transfer')
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    stage = parser.add_mutually_exclusive_group(required=True)
    stage.add_argument('--case', choices=('wide', 'tight', 'tube'))
    stage.add_argument('--score', type=Path, nargs=3)
    args = parser.parse_args()
    if args.score:
        result = score(args.score)
    elif args.case == 'tube':
        result = transfer()
    else:
        result = predict(args.case)
    _write(args.output, result)
