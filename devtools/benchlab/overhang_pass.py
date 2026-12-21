"""Sweep all aperture events on the middle plane of the overhang control."""

import argparse
import gzip
import json
from dataclasses import dataclass, replace
from fractions import Fraction as F
from itertools import combinations, pairwise
from pathlib import Path
from typing import Literal

from devtools.benchlab import raised_wall_pass as raised
from devtools.benchlab.corridor_path import trace
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import native_result
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import ProbeAtlas
from topomt.dfnd.data import DFNDData

INPUT = 'b4e72455706efb821bc1b8f16d07002881dd6a96ae003e4f9413bc39d6d226a8'
PROTOCOL = '1b99c79089c51e2143292c1095cd0ce474a1554ec8722e69aff84b63dc331e77'
REFERENCE = 'b99a713e1c2f136f05c867441050af66ae732df325fca5bdb9f7778155f2f491'
REGISTERED_STATES = (False, True, False, True, True)


@dataclass(frozen=True)
class Circle:
    """One expanded atom intersected with the dividing plane."""

    site: int
    y: F
    z: F
    radius2: F


def fixture() -> tuple[Model, dict]:
    """Attach the frozen overhang to the previously certified raised wall."""
    model, original = raised.fixture()
    raw = json.loads(_read('overhang_input_v1.json', INPUT))
    _read('overhang_protocol.md', PROTOCOL)
    if model.source_sha256 != raw['base_input_sha256']:
        raise ValueError('The overhang requires the frozen raised wall')
    u = original['unit_nm']
    atom = Atom(
        max(a.source_id for a in model.atoms) + 1,
        point([u * F(v) for v in raw['overhang_center_lattice_units']]),
        u * F(raw['overhang_radius_lattice_units']),
    )
    if not contains(model.domain, atom.center):
        raise ValueError('The overhang must preserve the atomic center hull')
    model = replace(model, atoms=(*model.atoms, atom), source_sha256=INPUT)
    return model, dict(
        unit_nm=u,
        window_nm=tuple(u * F(v) for v in raw['window_lattice_units']),
        reference_heights_nm=[u * F(v) for v in raw['reference_heights_lattice_units']],
        slab_half_width_nm=u * F(raw['reference_slab_half_width_lattice_units']),
    )


def _circles(model, low, high, plane_nm=F(0)):
    circles = []
    for a in model.atoms:
        x, y, z = a.center
        radius2 = (a.radius + model.probe) ** 2 - (x - plane_nm) ** 2
        if radius2 >= max(low - z, F(0), z - high) ** 2:
            circles.append(Circle(a.source_id, y, z, radius2))
    return circles


def _intersections(a, b, metric2, height_metric2):
    dy, dz = b.y - a.y, b.z - a.z
    d2 = metric2 * dy * dy + height_metric2 * dz * dz
    if d2 == 0:
        return
    t = (a.radius2 - b.radius2 + d2) / (2 * d2)
    arm2 = a.radius2 - t * t * d2
    if arm2 < 0:
        return
    arm = _sqrt(arm2 / (metric2 * height_metric2 * d2), 128)
    for sign in (-1, 1) if arm2 else (1,):
        yield (
            _exact(a.y + t * dy) + _exact(-sign * height_metric2 * dz) * arm,
            _exact(a.z + t * dz) + _exact(sign * metric2 * dy) * arm,
        )


def _fixed_edge_events(circles, left, right, metric2, height_metric2):
    for c in circles:
        for y in {left, right} | ({c.y} if left <= c.y <= right else set()):
            radius2 = c.radius2 - metric2 * (y - c.y) ** 2
            if radius2 < 0:
                continue
            reach = _sqrt(radius2 / height_metric2, 128)
            for sign in (-1, 1):
                yield (
                    _exact(c.z) + _exact(sign) * reach,
                    dict(
                        kind='extremum'
                        if y == c.y and left < y < right
                        else 'edge_contact',
                        atoms=[c.site],
                    ),
                )


def _moving_edge_events(circles, left, right, metric2, height_metric2, edge_slope):
    aa = height_metric2 + metric2 * edge_slope**2
    for circle in circles:
        reach = _sqrt(circle.radius2 / height_metric2, 128)
        for sign in (-1, 1):
            height = _exact(circle.z) + _exact(sign) * reach
            relative = _exact(circle.y) - _exact(edge_slope) * height
            if relative.upper >= left and relative.lower <= right:
                yield height, dict(kind='extremum', atoms=[circle.site])
        for edge in (left, right):
            delta = edge + edge_slope * circle.z - circle.y
            bb = metric2 * edge_slope * delta
            cc = metric2 * delta**2 - circle.radius2
            discriminant = bb**2 - aa * cc
            if discriminant >= 0:
                root = _sqrt(discriminant, 128)
                for sign in (-1, 1) if discriminant else (1,):
                    height = _exact(circle.z) + (
                        _exact(sign) * root - _exact(bb)
                    ) / _exact(aa)
                    yield height, dict(kind='edge_contact', atoms=[circle.site])


def _candidate_events(circles, left, right, metric2, height_metric2, edge_slope):
    if edge_slope:
        yield from _moving_edge_events(
            circles, left, right, metric2, height_metric2, edge_slope
        )
    else:
        yield from _fixed_edge_events(circles, left, right, metric2, height_metric2)
    for a, b in combinations(circles, 2):
        for y, height in _intersections(a, b, metric2, height_metric2):
            relative = y - _exact(edge_slope) * height if edge_slope else y
            if relative.upper >= left and relative.lower <= right:
                yield height, dict(kind='circle_intersection', atoms=[a.site, b.site])


def _events(circles, left, right, low, high, metric2, height_metric2, edge_slope):
    candidates = _candidate_events(
        circles, left, right, metric2, height_metric2, edge_slope
    )
    return _group_events(candidates, low, high)


def _group_events(candidates, low, high):
    rows = []
    boundary: dict[F, list[dict]] = {low: [], high: []}
    for height, data in sorted(
        candidates,
        key=lambda row: (row[0].lower, row[1]['atoms']),
    ):
        if height.upper < low or height.lower > high:
            continue
        if height.lower == height.upper and height.lower in boundary:
            boundary[height.lower].append(data)
            continue
        if height.lower <= low or height.upper >= high:
            raise ValueError('A sweep limit intersects a critical height enclosure')
        if rows and height.lower <= rows[-1][1]:
            rows[-1][1] = max(rows[-1][1], height.upper)
            rows[-1][2].append(data)
        else:
            rows.append([height.lower, height.upper, [data]])
    return rows, boundary


def _blocked_intervals(circles, height, left, right, metric2, height_metric2):
    for c in circles:
        r2 = c.radius2 - height_metric2 * (height - c.z) ** 2
        if r2 < 0:
            continue
        reach = _sqrt(r2 / metric2, 128)
        lo, hi = _exact(c.y) - reach, _exact(c.y) + reach
        if hi.upper < left or lo.lower > right:
            continue
        yield (
            _Interval(max(left, lo.lower), max(left, lo.upper)),
            _Interval(min(right, hi.lower), min(right, hi.upper)),
        )


def _gap_witnesses(circles, height, left, right, metric2=F(1), *, height_metric2=F(1)):
    """Return one rational point per proved gap between closed intervals."""
    intervals = sorted(
        _blocked_intervals(circles, height, left, right, metric2, height_metric2),
        key=lambda p: (p[0].lower, p[1].upper),
    )
    gaps = []
    tail = _exact(left)
    for lo, hi in [*intervals, (_exact(right), _exact(right))]:
        if lo.lower > tail.upper:
            gaps.append((tail.upper + lo.lower) / 2)
        elif lo.upper > tail.lower:
            raise ArithmeticError(
                'Interval bounds do not resolve a contact in the sampled line'
            )
        tail = _Interval(max(tail.lower, hi.lower), max(tail.upper, hi.upper))
    return gaps


@attributed('geometry', route='benchlab', retain=False)
def sweep(model: Model, cfg: dict, *, plane_nm: F = F(0)) -> dict:
    """Isolate critical heights before sampling the aperture in each band."""
    if not isinstance(model.domain, Box):
        raise ValueError('The middle-plane sweep uses a rectangular footprint')
    left, right = model.domain.lower[1], model.domain.upper[1]
    low, high = cfg['window_nm']
    if not model.domain.lower[2] <= low < high <= model.domain.upper[2]:
        raise ValueError('The sweep interval must lie inside the hull')
    if not model.domain.lower[0] < plane_nm < model.domain.upper[0]:
        raise ValueError('The separator must lie inside the hull')
    circles = _circles(model, low, high, plane_nm)
    return _sweep_circles(circles, left, right, low, high)


def _sweep_circles(
    circles,
    left,
    right,
    low,
    high,
    *,
    metric2=F(1),
    height_metric2=F(1),
    edge_slope=F(0),
    witness_field='witnesses_y_nm',
):
    events, boundary = _events(
        circles, left, right, low, high, metric2, height_metric2, edge_slope
    )
    return _sweep_rows(
        circles,
        low,
        high,
        events,
        boundary,
        lambda z: (left + edge_slope * z, right + edge_slope * z),
        metric2,
        height_metric2,
        witness_field,
    )


def _sweep_rows(
    circles, low, high, events, boundary, limits, metric2, height_metric2, witness_field
):
    rows = []
    bounds = [(low, low), *((a, b) for a, b, _ in events), (high, high)]
    for (_, bottom), (top, _) in pairwise(bounds):
        height = (bottom + top) / 2
        left, right = limits(height)
        witnesses = _gap_witnesses(
            circles,
            height,
            left,
            right,
            metric2,
            height_metric2=height_metric2,
        )
        rows.append(
            dict(
                height_band_nm=[str(bottom), str(top)],
                height_nm=str(height),
                gap_count=len(witnesses),
                **{witness_field: list(map(str, witnesses))},
            )
        )
    result = dict(
        active_atoms=[c.site for c in circles],
        bands=rows,
        events=[
            dict(height_nm=[str(a), str(b)], contributors=data) for a, b, data in events
        ],
    )
    # Exact limit events describe the boundary of the sweep, not a sampled band.
    boundary_events = [
        dict(side=side, height_nm=str(limit), contributors=boundary[limit])
        for side, limit in (('lower', low), ('upper', high))
        if boundary[limit]
    ]
    if boundary_events:
        result['boundary_events'] = boundary_events
    return result


def _span(model, bottom, top):
    domain = model.domain
    return replace(
        model,
        domain=Box(point((*domain.lower[:2], bottom)), point((*domain.upper[:2], top))),
    )


def _independent(model, base_units, height):
    checked = CheckedTopology(model, topology_certificate(model))
    row = checked.query_anchors(
        anchors={
            k: point((sign * base_units, 0, height))
            for k, sign in (('left', -1), ('right', 1))
        },
        pairs=[('left', 'right')],
    )
    return dict(
        height_nm=str(height),
        connected=row['pairs'][0]['connected'],
        inventory=[checked.result[k] for k in ('n_components', 'n_boundary_patches')],
        certificate_sha256=row['topology_certificate_sha256'],
    )


def reference() -> dict:
    """Verify the nonmonotone states with independent three-dimensional cells."""
    model, cfg = fixture()
    unit, width = cfg['unit_nm'], cfg['slab_half_width_nm']
    slabs = [
        _independent(_span(model, z - width, z + width), unit, z)
        for z in cfg['reference_heights_nm']
    ]
    closure = cfg['reference_heights_nm'][2]
    capped = _independent(_span(model, F(0), closure), unit, closure)
    full = _independent(model, unit, closure)
    if (
        tuple(r['connected'] for r in slabs) != REGISTERED_STATES
        or not capped['connected']
        or not full['connected']
    ):
        raise ArithmeticError(
            'The exact spatial reference disagrees with the prescribed closure control'
        )
    return dict(
        model_sha256=model.digest,
        protocol_sha256=PROTOCOL,
        slabs=slabs,
        capped_at_closure=capped,
        full=full,
    )


def read_reference() -> dict:
    """Receive the frozen power-cell reference for both exposure conditions."""
    return json.loads(
        gzip.decompress(_read('overhang_reference_v1.json.gz', REFERENCE))
    )


def _native_row(model, atlas, ends_x, height, gaps):
    ends = [(x, F(0)) for x in ends_x]
    owners = raised._on_slice(
        model, atlas, raised._section(model, atlas, height), ends, height
    )
    paths = []
    for y in gaps:
        path = [
            point((x, v, height))
            for x, v in (ends[0], (ends_x[0], y), (ends_x[1], y), ends[1])
        ]
        if not all(segment_is_free(model, a, b) for a, b in pairwise(path)):
            raise ArithmeticError(
                'A free middle-line interval lost its lateral connection'
            )
        paths.append([list(map(str, p)) for p in path])
    connected = owners[0] == owners[1]
    if connected != bool(paths):
        raise ArithmeticError(
            'The native sectional pieces disagree with the separating-line test'
        )
    return dict(
        height_nm=str(height), connected=connected, endpoint_pieces=owners, paths=paths
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Compare all separator bands with native slices and full-graph passage."""
    model, cfg = fixture()
    if model.digest != ref['model_sha256'] or PROTOCOL != ref['protocol_sha256']:
        raise ValueError('The reference belongs to a different overhang model')
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    data = getattr(topo, 'dfnd', None)
    if not isinstance(data, DFNDData) or data.dfn.region_graph is None:
        raise ArithmeticError('The overhang check needs the captured strict graph')
    graph = data.dfn.region_graph
    inventory = [len(graph[k]) for k in ('components', 'openings')]
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    unit = cfg['unit_nm']
    ends = (-unit, unit)
    schedule = sweep(model, cfg)
    bands = [
        _native_row(
            model, atlas, ends, F(r['height_nm']), list(map(F, r['witnesses_y_nm']))
        )
        for r in schedule['bands']
    ]
    registered = []
    domain = model.domain
    assert isinstance(domain, Box)
    circles = _circles(model, *cfg['window_nm'])
    for z, slab in zip(cfg['reference_heights_nm'], ref['slabs'], strict=True):
        row = _native_row(
            model,
            atlas,
            ends,
            z,
            _gap_witnesses(circles, z, domain.lower[1], domain.upper[1]),
        )
        if (
            row['height_nm'] != slab['height_nm']
            or row['connected'] != slab['connected']
        ):
            raise ArithmeticError(
                'The native slice disagrees with the matched thin slab'
            )
        registered.append(row)
    closure = cfg['reference_heights_nm'][2]
    passage = topo.get_point_passage(
        puw.quantity([-unit, 0, closure], 'nm'),
        puw.quantity([unit, 0, closure], 'nm'),
        backend=backend,
    )
    if passage['status'] != 'connected' or inventory != ref['full']['inventory']:
        raise ArithmeticError('The full DFN must preserve the interior bypass')
    traced = [
        [
            trace(model, data, [point(list(map(F, p))) for p in path])
            for path in row['paths']
        ]
        for row in bands
    ]
    return dict(
        full_passage={key: passage[key] for key in ('status', 'route')},
        full_inventory=inventory,
        schedule=schedule,
        native_bands=bands,
        registered=registered,
        traced_routes=traced,
        source_attribution=data.attribution,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    cli = parser.parse_args()
    _write(
        cli.output,
        reference()
        if cli.stage == 'reference'
        else observe(read_reference(), backend=cli.backend),
    )
