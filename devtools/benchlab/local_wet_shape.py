"""Bound depth and transverse width on the same inferred route spans."""

import argparse
import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import ceil
from pathlib import Path

from devtools.benchlab import curved_depressions as bends
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import contains
from topomt.dfnd.core.probe_regions import cross, dot, sub

Point = tuple[F, F, F]
Bounds = tuple[F, F]
UP = point((0, 0, 1))
DOWN = point((0, 0, -1))
ZERO = point((0, 0, 0))
SOURCE = STUDIES / 'wet_morphology_controls' / 'support_selection_v1.json.gz'


def wall_band(
    model: Model, a: Point, b: Point, offset: Point, ray: Point
) -> Bounds | None:
    """Bound first wall distance over an entire orthogonal rectangle of origins."""
    axis = point(sub(b, a))
    ray2 = dot(ray, ray)
    if not ray2 or dot(axis, offset) or dot(axis, ray) or dot(offset, ray):
        raise ValueError('The origin rectangle and ray must be orthogonal')
    corners = (a, b, along(a, offset, F(1)), along(b, offset, F(1)))
    if any(not contains(model.domain, p) for p in corners):
        return None
    stop = min(hull_distance(model, p, ray) for p in corners)
    size = _sqrt(ray2, 64)
    axes = [(v, dot(v, v)) for v in (axis, offset) if any(v)]
    possible: list[F] = []
    common: list[F] = []
    for atom in model.atoms:
        delta = sub(atom.center, a)
        s = dot(delta, ray) / ray2
        along_ray2 = s * s * ray2
        min2 = max2 = dot(delta, delta) - along_ray2
        for vector, length2 in axes:
            t = dot(delta, vector) / length2
            near = max(F(0), min(F(1), t))
            far = 0 if t >= F(1, 2) else 1
            min2 += length2 * near * (near - 2 * t)
            max2 += length2 * far * (far - 2 * t)
        radius2 = (atom.radius + model.probe) ** 2
        if min2 + along_ray2 <= radius2:
            return None
        if s <= 0 or min2 > radius2:
            continue
        earliest = _sqrt((radius2 - min2) / ray2, 64).upper
        possible.append(max(F(0), s - earliest))
        if max2 <= radius2:
            latest = _sqrt((radius2 - max2) / ray2, 64).lower
            common.append(s - latest)
    if not common or min(common) > stop:
        return None
    return min(possible) * size.lower, min(common) * size.upper


def _width(
    model: Model, a: Point, b: Point, offset: Point, side: Point
) -> Bounds | None:
    left = wall_band(model, a, b, offset, side)
    right = wall_band(model, a, b, offset, point([-v for v in side]))
    return (left[0] + right[0], left[1] + right[1]) if left and right else None


def _span(model: Model, a: Point, b: Point, top: F) -> dict:
    a, b = (point((p[0], p[1], top)) for p in (a, b))
    axis = point(sub(b, a))
    side = point(cross(UP, axis))
    length = _sqrt(dot(axis, axis), 64)
    result = dict(
        start_nm=list(map(str, a)),
        stop_nm=list(map(str, b)),
        length_nm=list(map(str, (length.lower, length.upper))),
        shape='unresolved',
    )
    depth = wall_band(model, a, b, ZERO, DOWN)
    if depth is None:
        return result
    # Enclose the width at half of each origin's own depth, even when
    # the depths along the route edge differ.
    shift, extra = depth[0] / 2, (depth[1] - depth[0]) / 2
    width = _width(
        model,
        point(along(a, DOWN, shift)),
        point(along(b, DOWN, shift)),
        point([extra * v for v in DOWN]),
        side,
    )
    result['depth_nm'] = list(map(str, depth))
    if width is not None:
        result.update(
            width_nm=list(map(str, width)),
            shape=controls.development_shape(depth, width, True),
        )
    return result


def _supported_runs(spans: list[dict]) -> list[dict]:
    out: list[dict] = []
    previous_shape = 'unresolved'
    for span in spans:
        label = span['shape']
        if label == 'unresolved':
            previous_shape = label
            continue
        guaranteed = F(span['length_nm'][0])
        width = F(span['width_nm'][1])
        start, end = span['start_nm'], span['stop_nm']
        if previous_shape == label and out[-1]['stop_nm'] == start:
            old = out[-1]
            old['length_lower_nm'] += guaranteed
            old['max_width_upper_nm'] = max(width, old['max_width_upper_nm'])
            old['stop_nm'] = end
        else:
            out.append(
                dict(
                    shape=label,
                    start_nm=start,
                    stop_nm=end,
                    length_lower_nm=guaranteed,
                    max_width_upper_nm=width,
                )
            )
        previous_shape = label
    return [
        {
            **run,
            'length_lower_nm': str(run['length_lower_nm']),
            'max_width_upper_nm': str(run['max_width_upper_nm']),
        }
        for run in out
        if run['length_lower_nm'] > run['max_width_upper_nm']
    ]


def _aligned_and_transverse(model: Model, span: dict) -> dict:
    a, b = (point(list(map(F, span[key]))) for key in ('start_nm', 'stop_nm'))
    axis = point(sub(b, a))
    roof = point(along(a, axis, F(1, 2)))
    depth = wall_band(model, roof, roof, ZERO, DOWN)
    if depth is None:
        raise ArithmeticError(
            'The selected station disagrees with its depth certificate'
        )
    p = point(along(roof, DOWN, (depth[0] + depth[1]) / 4))
    directions = {'across': point(cross(UP, axis)), 'along': axis}
    return {
        key: list(map(str, width)) if (width := _width(model, p, p, ZERO, v)) else None
        for key, v in directions.items()
    }


def _measure_spans(
    model: Model, path: list[Point], max_span: F, *, roof_z: F | None = None
) -> list[dict]:
    if max_span <= 0:
        raise ValueError('Expected a positive measurement scale')
    if roof_z is None:
        if not isinstance(model.domain, Box):
            raise ValueError('Specify the horizontal roof for a non-box hull')
        roof_z = model.domain.upper[2]
    spans: list[dict] = []
    for a, b in pairwise(path):
        edge = point(sub(b, a))
        size = _sqrt(dot(edge, edge), 64).upper
        count = ceil(size / max_span)
        pairs = pairwise(point(along(a, edge, F(i, count))) for i in range(count + 1))
        spans.extend(_span(model, lo, hi, roof_z) for lo, hi in pairs)
    return spans


def _profile(record: dict, model: Model) -> dict:
    if record['model_sha256'] != model.digest:
        raise ValueError('Expected the original planar control capture')
    layer = record['layers'][0]
    path = [point(list(map(F, p))) for p in layer['path_nm']]
    spans = _measure_spans(model, path, model.probe)
    accepted = _supported_runs(spans)
    labels = {run['shape'] for run in accepted}
    out = dict(
        case=record['system'],
        parent=record['parent'],
        result_key=record['result_key'],
        summary='mixed' if len(labels) > 1 else next(iter(labels), 'unresolved'),
        spans=spans,
        accepted_runs=accepted,
    )
    if record['system'] == 'narrow':
        out['competing_widths_nm'] = _aligned_and_transverse(
            model, spans[len(spans) // 2]
        )
    return out


def study() -> dict:
    """Measure the same supports in the straight, stepped and bent controls."""
    with gzip.open(SOURCE, 'rt') as handle:
        observations = json.load(handle)
    return dict(
        schema='topomt.benchlab.local-wet-shape/1',
        route_archive_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        shape=[
            _profile(
                r,
                controls.fixture(r['system'])[0]
                if r['system'] in controls.CASES
                else bends.fixture(r['system']),
            )
            for r in observations['planar']
        ],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
