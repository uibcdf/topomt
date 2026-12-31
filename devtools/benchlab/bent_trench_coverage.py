"""Measure the reach and overlap of two longitudinal bands in the bent trench."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from math import lcm
from pathlib import Path

import numpy as np

from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.partly_covered_groove import _box_margin
from devtools.benchlab.strip_coverage_reference import root_floor
from devtools.benchlab.well_collar import _bounds
from devtools.reference_validator.model import Box, Model, point
from topomt import pyunitwizard as puw

CASE = trench.ROOT / 'docs/content/benchlab/synthetic/bent_trench_width'
PROTOCOL = '304de0bdc02f78b1308cb015bfbcb3b9e40d6843558c2f3d68a2b24c2fce15ca'
COURSE = '01217ef1bbb6271875cb7c0fc29efdddd125403bea16d1f0bf6a44c132e223b0'
KINDS = ('cleft_only', 'groove_only', 'overlap', 'outside')
H = trench.H
Bounds = tuple[F, F]
Axes = tuple[tuple[F, F], tuple[F, F]]


def _vector_bounds(edges, center):
    edges = np.asarray(edges, dtype=np.int64) - center
    a, b = edges[:-1], edges[1:]
    return np.minimum(a**2, b**2), np.maximum(a**2, b**2)


def square_bounds(origin, columns, x_edges, y_edges, scale):
    """Bound squared horizontal distances and areas in one unit square."""
    # A candidate corner can only be on the boundary of a tile.
    # Its distance to each axis therefore has endpoint extrema.
    shape = (len(x_edges) - 1, len(y_edges) - 1)
    floor = np.full((2, *shape), 2 * scale**2, dtype=np.int64)
    wall = floor.copy()
    for i, j in product((0, 1), repeat=2):
        x = _vector_bounds(x_edges, i * scale)
        y = _vector_bounds(y_edges, j * scale)
        distance = np.array([a[:, None] + b for a, b in zip(x, y, strict=True)])
        np.minimum(floor, distance, out=floor)
        if (origin[0] + i, origin[1] + j) in columns:
            np.minimum(wall, distance, out=wall)
    return floor, wall, np.diff(x_edges)[:, None] * np.diff(y_edges)


def vertical_prefix(stop, gap, scale):
    """Measure the allowed parts of all periods between zero and stop."""
    periods, remainder = np.divmod(stop, scale)
    free_period = np.maximum(0, scale - 2 * gap)
    return periods * free_period + np.clip(remainder - gap, 0, free_period)


def _threshold(distance2, radius2):
    min_radicand = radius2 - distance2[1]
    max_radicand = radius2 - distance2[0]
    lower = root_floor(min_radicand)
    upper = root_floor(max_radicand)
    upper += upper**2 < max_radicand
    return lower, upper


def square_weights(floor, wall, area, scale):
    """Enclose free volume and roof area at the fixed expanded radius."""
    radius2 = scale**2
    lower_floor, upper_floor = _threshold(floor, radius2)
    lower_gap, upper_gap = _threshold(wall, radius2)
    volume = np.array(
        [
            vertical_prefix(4 * scale, gap, scale) - vertical_prefix(stop, gap, scale)
            for gap, stop in ((upper_gap, upper_floor), (lower_gap, lower_floor))
        ]
    )
    opening = wall > radius2
    return volume * area, opening * area


def kind(i: int, j: int) -> str:
    """Map one arrangement sector to its combination of band memberships."""
    return {
        (True, False): 'cleft_only',
        (False, True): 'groove_only',
        (True, True): 'overlap',
        (False, False): 'outside',
    }[i == 1, j == 1]


def share(piece: Bounds, whole: Bounds) -> Bounds:
    """Bound a fraction using separate positive-denominator bounds."""
    return piece[0] / whole[1], min(F(1), piece[1] / whole[0])


def _lattice_box(model: Model) -> tuple[int, int, int, int]:
    box = model.domain
    if not isinstance(box, Box) or box.lower[2] != 0 or box.upper[2] != 4 * H:
        raise ValueError('Expected a four-layer lattice above a complete floor')
    coordinates = [q / H for p in (box.lower, box.upper) for q in p[:2]]
    if any(q.denominator != 1 for q in coordinates):
        raise ValueError('The hull must end on lattice sites')
    x0, y0, x1, y1 = map(int, coordinates)
    return x0, y0, x1, y1


def _columns(model: Model) -> set[tuple[int, int]]:
    x0, y0, x1, y1 = _lattice_box(model)
    heights: dict[tuple[int, int], set[int]] = {}
    for atom in model.atoms:
        x, y, z = (v / H for v in atom.center)
        if (
            x.denominator != 1
            or y.denominator != 1
            or z.denominator != 1
            or atom.radius + model.probe != H
            or not (x0 <= x <= x1 and y0 <= y <= y1)
        ):
            raise ValueError('The calculation requires complete unit lattice columns')
        heights.setdefault((int(x), int(y)), set()).add(int(z))
    if len(heights) != (x1 - x0 + 1) * (y1 - y0 + 1) or any(
        z not in ({0}, {0, 1, 2, 3, 4}) for z in heights.values()
    ):
        raise ValueError('Incomplete floor or unexpected retained column')
    return {p for p, z in heights.items() if len(z) == 5}


def _add(a: Bounds, b: Bounds) -> Bounds:
    return a[0] + b[0], a[1] + b[1]


def _pair(a: Bounds) -> list[str]:
    return list(map(str, a))


def _parse_bounds(values: list[str]) -> Bounds:
    lo, hi = map(F, values)
    return lo, hi


def _key(i: int, j: int) -> str:
    return f'{i},{j}'


def _edges(positions, start, scale, n):
    return sorted(
        set(range(0, scale + 1, scale // n))
        | {int(p - start) for p in positions if start < p < start + scale}
    )


def _side(x, stops):
    return sum(x > p for p in stops)


def measure(model: Model, bounds: Axes, n: int) -> dict:
    """Independently enclose all nine sector measures on a dyadic grid."""
    if n not in (32, 64, 128, 256, 512):
        raise ValueError('Unexpected resolution')
    columns = _columns(model)
    x0, y0, x1, y1 = _lattice_box(model)
    coordinates = tuple(tuple(x / H for x in pair) for pair in bounds)
    scale = n * lcm(*(x.denominator for pair in coordinates for x in pair))
    if 4 * (x1 - x0) * (y1 - y0) * scale**3 >= 1 << 63:
        raise ValueError('The integer measure could overflow')
    xcuts, ycuts = ([int(x * scale) for x in pair] for pair in coordinates)
    sectors = {(i, j): [[0, 0], [0, 0]] for i, j in product(range(3), repeat=2)}
    for x, y in product(range(x0, x1), range(y0, y1)):
        xx = _edges(xcuts, x * scale, scale, n)
        yy = _edges(ycuts, y * scale, scale, n)
        floor, wall, area = square_bounds((x, y), columns, xx, yy, scale)
        weights = square_weights(floor, wall, area, scale)
        ii = np.array([_side(x * scale + F(a + b, 2), xcuts) for a, b in pairwise(xx)])
        jj = np.array([_side(y * scale + F(a + b, 2), ycuts) for a, b in pairwise(yy)])
        for i, j in product(np.unique(ii), np.unique(jj)):
            block = (ii[:, None] == i) & (jj == j)
            for pair, weight in zip(sectors[int(i), int(j)], weights, strict=True):
                for k in (0, 1):
                    pair[k] += int(weight[k, block].sum())
    names = ('volume_nm3', 'opening_nm2')
    result = {}
    for name, dim, n_dim in zip(names, (3, 2), (0, 1), strict=True):
        zero = F(0), F(0)
        groups = dict.fromkeys(KINDS, zero)
        whole = zero
        rows = {}
        for (i, j), amounts in sectors.items():
            lo, hi = (F(v, scale**dim) * H**dim for v in amounts[n_dim])
            rows[_key(i, j)] = _pair((lo, hi))
            groups[kind(i, j)] = _add(groups[kind(i, j)], (lo, hi))
            whole = _add(whole, (lo, hi))
        result[name] = dict(
            total=_pair(whole),
            sectors=rows,
            measures={k: _pair(v) for k, v in groups.items()},
            shares={k: _pair(share(v, whole)) for k, v in groups.items()},
        )
    return result


def _inputs() -> tuple[dict, tuple, Axes]:
    source = _read(CASE / 'course_v1.json.gz', COURSE)
    if (
        sha256(
            (
                trench.ROOT / 'devguide/DFND/bent_trench_coverage_protocol.md'
            ).read_bytes()
        ).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The reserved coverage protocol changed')
    locations = {}
    for scale, result in source['scales'].items():
        runs = result['runs']
        if [r['shape'] for r in runs] != ['cleft_candidate', 'groove_candidate']:
            raise ValueError('Unexpected original run order')
        locations[scale] = tuple(
            point((F(q[0]), F(q[1]), trench.HEIGHT))
            for run in runs
            for q in (run['start_nm'], run['stop_nm'])
        )
    first = locations['1']
    if any(row != first for row in locations.values()):
        raise ValueError('Window scales disagree about bands')
    a, b, c, d = first
    return source, first, ((a[0], b[0]), (c[1], d[1]))


def _cores(model: Model, total: Bounds) -> dict:
    along = trench._strip_paths()
    cores = {}
    for name, side, cross, extent in (
        ('cleft', 0, 1, F(15, 16)),
        ('groove', 1, 0, F(31, 16)),
    ):
        a, b = along['horizontal' if side == 0 else 'vertical']
        low, high = [*a], [*b]
        low[cross], high[cross] = -extent * H, extent * H
        low[2], high[2] = F(17, 16) * H, trench.TOP
        box = Box(point(low), point(high))
        margin = _box_margin(model, box)
        if margin <= 0:
            raise ArithmeticError('The declared prism is not strictly clear')
        volume = (b[side] - a[side]) * (2 * extent * H) * (high[2] - low[2])
        cores[name] = dict(
            lower_nm=list(map(str, box.lower)),
            upper_nm=list(map(str, box.upper)),
            margin_nm2=str(margin),
            volume_nm3=str(volume),
            volume_share=_pair(share((volume, volume), total)),
        )
    return cores


def reference(model: Model, bounds: Axes) -> dict:
    """Resolve the reserved coverage bounds before comparing native output."""
    widths = {}
    for n in (32, 64, 128, 256, 512):
        archive = measure(model, bounds, n)
        largest = max(
            F(hi) - F(lo)
            for metric in archive.values()
            for lo, hi in metric['shares'].values()
        )
        widths[str(n)] = str(largest)
        if largest <= F(1, 100):
            return dict(
                **archive,
                max_fraction_width_by_grid=widths,
                cores=_cores(model, _parse_bounds(archive['volume_nm3']['total'])),
            )
    raise ArithmeticError('The grid no longer resolves the declared coverage')


def _checked(value: Bounds, expected: list[str]) -> list[str]:
    lo, hi = _parse_bounds(expected)
    if max(value[0], lo) > min(value[1], hi):
        raise ArithmeticError('The public interval differs from the lattice bounds')
    return _pair(value)


def axis_plane(row: dict) -> tuple[int, F]:
    """Read an axis-aligned plane's coordinate from its homogeneous coefficients."""
    axes = [i for i, v in enumerate(row['normal']) if v]
    if len(axes) != 1 or row['normal'][axes[0]] <= 0:
        raise ValueError('Expected a positively oriented coordinate plane')
    (axis,) = axes
    return axis, F(row['offset_nm']) / row['normal'][axis]


def receive(
    model: Model, course: dict, stations: tuple, bounds: Axes, expected: dict
) -> dict:
    """Compare the public plane partition with the independent sector measures."""
    topo, raw = trench._capture(model, 'python')
    before = _state(topo, raw)
    registry = topo.to_records()
    graph = topo.dfnd.dfn.region_graph
    if (
        model.digest != course['reference']['model_sha256']
        or before != course['state']
        or len(graph['components']) != 1
        or len(graph['openings']) != 1
    ):
        raise ArithmeticError('The original strict parent or physical opening changed')
    parent, opening = course['routes']['parent'], course['routes']['opening_id']
    total = _checked(
        _bounds(topo.get_feature_center_volume(parent)['interval'], 'nm**3'),
        expected['volume_nm3']['total'],
    )
    area = _checked(
        _bounds(topo.get_feature_opening_areas(parent)['interval'], 'nm**2'),
        expected['opening_nm2']['total'],
    )
    x, y = (1, 0, 0), (0, 1, 0)
    query = [
        (puw.quantity(p, 'nm'), normal)
        for p, normal in zip(stations, (x, x, y, y), strict=True)
    ]
    report = topo.get_feature_joint_partition(parent, query, include_volumes=True)
    if report['status'] not in ('separating', 'bypass') or not report['parts']:
        raise ArithmeticError('The joint partition did not produce parts')
    plane_map = {axis_plane(row): i for i, row in enumerate(report['planes'])}
    if set(plane_map) != {
        (axis, p) for axis, values in enumerate(bounds) for p in values
    }:
        raise ArithmeticError('Changed arrangement planes')
    sectors: dict[str, Bounds] = {}
    opening_sectors = set()
    for part in report['parts'].values():
        sides = [
            tuple(part['sector'][plane_map[axis, p]] for p in ends)
            for axis, ends in enumerate(bounds)
        ]
        by_side = {(-1, -1): 0, (1, -1): 1, (1, 1): 2}
        key = _key(*(by_side[s] for s in sides))
        sectors[key] = _add(
            sectors.get(key, (F(0), F(0))), _bounds(part['volume_interval'], 'nm**3')
        )
        if part['opening_ids']:
            if part['opening_ids'] != [opening]:
                raise ArithmeticError('Unexpected aperture identity in a sector')
            opening_sectors.add(key)
    volumes = {
        k: _checked(sectors.get(k, (F(0), F(0))), v)
        for k, v in expected['volume_nm3']['sectors'].items()
    }
    opening_bounds = expected['opening_nm2']['sectors']
    required = {k for k, v in opening_bounds.items() if F(v[0]) > 0}
    possible = {k for k, v in opening_bounds.items() if F(v[1]) > 0}
    if not (required <= opening_sectors <= possible):
        raise ArithmeticError('A sector has incompatible opening incidence')
    recovered = (
        sum((v[0] for v in sectors.values()), F(0)),
        sum((v[1] for v in sectors.values()), F(0)),
    )
    _checked(recovered, total)
    if before != _state(topo, raw) or registry != topo.to_records():
        raise ArithmeticError('The plane comparison changed the capture')
    zero = F(0), F(0)
    groups = dict.fromkeys(KINDS, zero)
    for i, j in product(range(3), repeat=2):
        label = kind(i, j)
        groups[label] = _add(groups[label], sectors.get(_key(i, j), zero))
    return dict(
        parent=parent,
        opening=opening,
        state=before,
        partition_key=report['partition_key'],
        opening_sectors=sorted(opening_sectors),
        part_count=len(report['parts']),
        total_nm3=total,
        opening_nm2=area,
        volume_sectors_nm3=volumes,
        volume_measures_nm3={k: _pair(v) for k, v in groups.items()},
        volume_shares={
            k: _pair(share(v, _parse_bounds(total))) for k, v in groups.items()
        },
    )


def study(*, reference_only: bool = False) -> dict:
    """Build the reference and optionally check the native coverage measures."""
    course, stations, bands = _inputs()
    model = trench.fixture()
    expected = reference(model, bands)
    return dict(
        schema='topomt.benchlab.bent-trench-coverage/1',
        course_sha256=COURSE,
        protocol_sha256=PROTOCOL,
        bands_nm=[_pair(b) for b in bands],
        reference=expected,
        public=None
        if reference_only
        else receive(model, course, stations, bands, expected),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--reference-only', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(reference_only=args.reference_only))
