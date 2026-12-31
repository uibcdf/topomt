"""Compare supported directions on archived courses and paths below window pairs."""

import argparse
from bisect import bisect_right
from dataclasses import replace
from fractions import Fraction as F
from itertools import accumulate, combinations, pairwise
from pathlib import Path

from devtools.benchlab import curved_depressions as bends
from devtools.benchlab import local_wet_shape as local
from devtools.benchlab import slotted_trench as slot
from devtools.benchlab import slotted_trench_reference as slot_ref
from devtools.benchlab import u_section_reference as u
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.wall_rays import along
from devtools.benchlab.wet_morphology_controls import development_shape
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd.core.probe_regions import cross, dot, sub

Point = tuple[F, F, F]
Bounds = tuple[F, F]
SCALES = (1, 2, 4)
SOURCES = {
    'curved_groove/shallow_section_routes_v1.json.gz': '6d0fc28d4796aa377091b615a86b01b157aa2af7d763afb887fdd7e5f263ede8',
    'open_u_channel/join_v1.json.gz': '6a0f0f5e46b3798435d42adde9b0ed0b1247a107608ecf6533690c2af029fe11',
    'wet_morphology_controls/folded_course_transfer_v1.json.gz': '1e0bdc6f2dadd31440ace20c2ca6d71961ecab58baa4df59b1d8dc8eb25290fd',
}


def _point(values: list[str]) -> Point:
    return point(list(map(F, values)))


def _bounds(values: list[str]) -> Bounds:
    lower, upper = map(F, values)
    return lower, upper


def _source(name: str) -> dict:
    return _read(slot_ref.CASE.parent / name, SOURCES[name])


class Course:
    """Interpolate along a frozen planar course using rational upper lengths."""

    def __init__(self, points: list[Point]):
        edges = [point(sub(b, a)) for a, b in pairwise(points)]
        if not edges or any(e[2] or not any(e) for e in edges):
            raise ValueError('Expected consecutive distinct points on one plane')
        self.points = points
        self.distances = list(
            accumulate((_sqrt(dot(e, e), 48).upper for e in edges), initial=F(0))
        )

    def _at(self, distance: F) -> Point:
        if distance <= 0:
            return self.points[0]
        if distance >= self.distances[-1]:
            return self.points[-1]
        i = bisect_right(self.distances, distance) - 1
        a, b = self.points[i : i + 2]
        start, stop = self.distances[i : i + 2]
        return point(along(a, sub(b, a), (distance - start) / (stop - start)))

    def chord(self, index: int, radius: F) -> tuple[Point, Point]:
        """Return the endpoints of a window centered on a span."""
        middle = (self.distances[index] + self.distances[index + 1]) / 2
        return self._at(middle - radius), self._at(middle + radius)


def forward_length(a: Point, b: Point, direction: Point) -> Bounds:
    """Bound the span's forward projection onto the chosen direction."""
    advance = max(F(0), dot(sub(b, a), direction))
    length = _sqrt(advance**2 / dot(direction, direction), 64)
    return length.lower, length.upper


def width_bounds(
    model: Model, a: Point, b: Point, depth: Bounds, direction: Point
) -> Bounds | None:
    """Bound the width on the original span using rays normal to the secant."""
    ray = point(cross(local.UP, direction))
    ray2 = dot(ray, ray)
    if direction[2] or not ray2 or a[2] != b[2]:
        raise ValueError('Expected a nonzero direction in the measurement plane')
    shift = dot(sub(b, a), ray) / ray2
    distance = _sqrt(shift**2 * ray2, 64).upper
    # Orthogonalize the origin strip. Its varying signed shift along the
    # ray cancels from the sum of the two first contact distances, provided
    # that no origin moves past either contact.
    start = point(along(a, local.DOWN, depth[0] / 2))
    stop = point(along(along(b, ray, -shift), local.DOWN, depth[0] / 2))
    offset = point([v * (depth[1] - depth[0]) / 2 for v in local.DOWN])
    left = local.wall_band(model, start, stop, offset, ray)
    right = local.wall_band(model, start, stop, offset, point([-v for v in ray]))
    if left is None or right is None:
        return None
    if (shift > 0 and left[0] <= distance) or (shift < 0 and right[0] <= distance):
        return None
    return left[0] + right[0], left[1] + right[1]


def measure(model: Model, spans: list[dict], height: F, window: F) -> dict:
    """Re-measure the same spans, retaining unresolved directions and contacts."""
    if not spans or any(a['stop_nm'] != b['start_nm'] for a, b in pairwise(spans)):
        raise ValueError('Expected contiguous measurement spans')
    roof = [_point(spans[0]['start_nm']), *(_point(s['stop_nm']) for s in spans)]
    if any(p[2] != roof[0][2] or p[2] <= height for p in roof):
        raise ValueError('This replay requires a horizontal roof above the course')
    course = Course([point((a, b, height)) for a, b, _ in roof])
    rows = []
    for index, (a, b) in enumerate(pairwise(roof)):
        span = spans[index]
        start, stop = course.chord(index, window)
        direction = point(sub(stop, start))
        row = {
            'start_nm': span['start_nm'],
            'stop_nm': span['stop_nm'],
            'depth_nm': span.get('depth_nm'),
            'shape': 'unresolved',
            'direction': list(map(str, direction)),
            'status': 'measured',
        }
        width = None
        if not any(direction) or dot(sub(b, a), direction) < 0:
            row['status'] = 'ambiguous_direction'
        elif not segment_is_free(model, start, stop):
            row['status'] = 'blocked_chord'
        elif row['depth_nm'] is None:
            row['status'] = 'missing_depth'
        else:
            depth = _bounds(row['depth_nm'])
            width = width_bounds(model, a, b, depth, direction)
            if width is not None:
                row.update(
                    width_nm=list(map(str, width)),
                    length_nm=list(map(str, forward_length(a, b, direction))),
                    shape=development_shape(depth, width, True),
                )
            else:
                row['status'] = 'missing_width'
        rows.append(row)
    return dict(spans=rows, runs=local._supported_runs(rows))


def window_comparison() -> dict:
    """Compare same-face aperture connections at independently checked depths."""
    probe = slot_ref.PROBES[1]
    model = slot_ref.fixture('slot', probe)
    positions = slot_ref.positions(model)
    exits = [p for name, p in positions.items() if name.startswith('offset_')]
    depth = slot_ref.H / 8
    pairs = []
    for a, b in combinations(exits, 2):
        a_low, b_low = (point(along(p, local.DOWN, depth)) for p in (a, b))
        clear = all(
            segment_is_free(model, p, q) for p, q in pairwise((a, a_low, b_low, b))
        )
        pairs.append((segment_is_free(model, a, b), clear))
    archived = _source('open_u_channel/join_v1.json.gz')['cases']['original']
    source = u.model('original')
    search = archived['search']
    if source.digest != archived['model'] or search['status'] != 'resolved':
        raise ValueError('Unexpected open U reference')
    roof = _point(archived['anchors_nm'][0])[2]
    lower = roof - F(search['separate_nm'])
    upper = roof - F(search['connected_nm'])
    return {
        'slot': dict(
            windows=len(exits),
            pairs=len(pairs),
            paths_open=sum(clear for _, clear in pairs),
            roof_paths_open=sum(clear for clear, _ in pairs),
            depth_upper_nm=str(depth),
        ),
        'u': dict(windows=len(archived['selected']), depth_nm=[str(lower), str(upper)]),
    }


def _scale_replay(model: Model, spans: list[dict], z: F) -> dict:
    return {
        str(scale): measure(model, spans, z, scale * model.probe) for scale in SCALES
    }


def _trench_replay() -> dict:
    cases = {}
    for name in slot.DIGESTS:
        rounds = []
        for row in slot.read(name):
            probe = F(row['probe_nm'])
            ordinary = row['automatic']
            result = dict(probe_nm=str(probe), status=ordinary['status'])
            if ordinary['status'] == 'measured':
                z = _point(ordinary['route']['path_nm'][0])[2]
                result['scales'] = _scale_replay(
                    slot_ref.fixture(name, probe), ordinary['spans'], z
                )
            rounds.append(result)
        cases[name] = rounds
    return cases


def _bend_replay() -> list[dict]:
    source = bends.fixture('shallow')
    archive = _source('curved_groove/shallow_section_routes_v1.json.gz')
    rounds = []
    for row in archive['profiles']:
        model = replace(source, probe=F(row['probe_nm']))
        if model.digest != row['model_sha256']:
            raise ValueError('Unexpected bend source')
        section = row['sections'][0]
        if section['depth_in_probe_radii'] != '1/2':
            raise ValueError('Unexpected bend section')
        path = [_point(p) for p in section['path_nm']]
        spans = local._measure_spans(model, path, model.probe)
        rounds.append(
            dict(
                probe_nm=row['probe_nm'],
                original_runs=local._supported_runs(spans),
                scales=_scale_replay(model, spans, path[0][2]),
            )
        )
    return rounds


def study() -> dict:
    """Replay the two fixed controls and record applicability at the folded mouth."""
    folds = _source('wet_morphology_controls/folded_course_transfer_v1.json.gz')[
        'corner'
    ]
    return dict(
        schema='topomt.benchlab.trench-course-review/1',
        sources_sha256={**SOURCES, **slot.DIGESTS},
        trenches=_trench_replay(),
        bent=_bend_replay(),
        corner_carrier_planes=[row['planes'] for row in folds],
        windows=window_comparison(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
