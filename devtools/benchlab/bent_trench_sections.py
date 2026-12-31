"""Follow measured runs through identified planar portals in the bent trench."""

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _state
from devtools.benchlab.well_collar import _bounds
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd.core.section_partition import SectionAtlas, face_polygon
from topomt.dfnd.feature_joint_partition import (
    _arrangement_parts,
    _portals,
    _remaining,
    _selected_planes,
)
from topomt.dfnd.feature_section_partition import _original_locator, _with_volumes

Point = tuple[F, F, F]
Cut = tuple[int, F]
Bounds = tuple[F, F]
PROTOCOL = '7df8272458d22965d3e6179e575a06a7e6bb353e7c285dfc9253e5bb83d2319d'
COVERAGE = 'cd2793ef4e5766448e89397caa1774cf19b0a4bd8555bb5b681d958261bbea87'
NORMALS = (point((1, 0, 0)), point((0, 1, 0)))


@dataclass(frozen=True)
class Span:
    """A positive-length route interval inside one open arrangement sector."""

    start: Point
    end: Point
    signs: tuple[int, ...]


def _interpolate(a: Point, b: Point, t: F) -> Point:
    return point([u + t * (v - u) for u, v in zip(a, b, strict=True)])


def _signs(p: Point, cuts: tuple[Cut, ...]) -> tuple[int, ...]:
    return tuple((p[i] > x) - (p[i] < x) for i, x in cuts)


def trace(path: list[Point], cuts: tuple[Cut, ...]) -> list[Span] | None:
    """Split a measured polyline at rational events, or leave a tie unresolved."""
    spans = []
    for a, b in pairwise(path):
        if a == b:
            continue
        if any(a[i] == b[i] == x for i, x in cuts):
            return None
        parameters = {F(0), F(1)}
        parameters.update(
            (x - a[i]) / (b[i] - a[i])
            for i, x in cuts
            if min(a[i], b[i]) < x < max(a[i], b[i])
        )
        for lo, hi in pairwise(sorted(parameters)):
            middle = _interpolate(a, b, (lo + hi) / 2)
            spans.append(
                Span(
                    _interpolate(a, b, lo), _interpolate(a, b, hi), _signs(middle, cuts)
                )
            )
    for before, after in pairwise(spans):
        if sum(x != y for x, y in zip(before.signs, after.signs, strict=True)) > 1:
            return None
    return spans or None


def station(path: list[Point], axis: int, offset: F) -> Point:
    """Find the unique measured crossing with a specified transverse plane."""
    events = set()
    for a, b in pairwise(path):
        if a[axis] == b[axis] == offset:
            raise ValueError('The section has no unique route station')
        if min(a[axis], b[axis]) <= offset <= max(a[axis], b[axis]):
            events.add(_interpolate(a, b, (offset - a[axis]) / (b[axis] - a[axis])))
    if len(events) != 1:
        raise ValueError('The section has no unique route station')
    return events.pop()


def _from_record(values: list[str]) -> Point:
    return point(list(map(F, values)))


def _inputs() -> tuple[dict, dict, dict[str, list[Point]], list]:
    course, positions, _ = coverage._inputs()
    prior = _read(coverage.CASE / 'coverage_v1.json.gz', COVERAGE)
    if (
        sha256(
            (
                trench.ROOT / 'devguide/DFND/bent_trench_connected_sections_protocol.md'
            ).read_bytes()
        ).hexdigest()
        != PROTOCOL
        or prior['course_sha256'] != coverage.COURSE
    ):
        raise ValueError('The reserved section comparison changed')
    reader = course['readback']
    routes = {}
    for row in reader['observations']:
        if row['window_each_side_in_probe_radii'] != '1' or row['shape'] is None:
            continue
        name = row['shape'].removesuffix('_candidate')
        if name in routes:
            raise ValueError('The held-out shape has more than one observed run')
        key = row['location']['route']
        routes[name] = [_from_record(p) for p in reader['routes'][key]['route_nm']]
    if set(routes) != {'cleft', 'groove'}:
        raise ValueError('The frozen reader did not retain both local shapes')
    x, y = NORMALS
    return course, prior, routes, list(zip(positions, (x, x, y, y), strict=True))


class Arrangement:
    """Bind exact plane parts and the portal witnesses to the captured parent."""

    def __init__(self, topo, stations: list, *, geometry=None):
        data = topo.dfnd
        graph = data.dfn.region_graph
        (component,) = graph['components']
        if geometry is None:
            geometry = SectionAtlas(data.network, data.dfn.query.probe_radius)
        self.geometry = geometry
        self.planes, supports, blocked, self.records = _selected_planes(
            geometry, stations
        )
        self.cuts = tuple(map(coverage.axis_plane, self.records))
        self.sectors = geometry.arrangement(self.planes)
        locate = _original_locator(data, graph, geometry.atlas, backend='python')
        self.parts, owners, self.offsets, clipped = _arrangement_parts(
            geometry, self.sectors, self.planes, locate, component
        )
        self.portals = _portals(
            geometry,
            self.sectors,
            self.offsets,
            owners,
            self.parts,
            self.planes,
            supports,
            blocked,
        )
        measured = _with_volumes(geometry, data, graph, component, self.parts, clipped)
        _remaining(self.parts, self.portals, measured)
        self.by_portal = {
            (r['plane_id'], tuple(r['part_ids']), tuple(r['witness_nm'])): pid
            for pid, r in self.portals.items()
        }

    def part(self, p: Point, signs: tuple[int, ...]) -> int:
        """Locate an interior witness in a single clipped connected piece."""
        if 0 in signs:
            raise ValueError('Expected a probe center strictly inside a sector')
        scaled = tuple(x * self.geometry.atlas.scale for x in p)
        i = self.sectors[signs][1].locate(scaled) + self.offsets[signs]
        if i not in self.parts:
            raise ValueError('The selected part belongs to another component')
        return i

    @cache
    def face(self, plane: int, lower: tuple[int, ...]):
        """Restrict the plane to the adjacent sector before locating its opening."""
        polygon = face_polygon(self.sectors[lower][0], self.planes[plane])
        return self.geometry.atlas.polygon(polygon)

    def portal(self, plane: int, a: Span, ia: int, b: Span, ib: int) -> int:
        """Resolve the exact planar piece crossed at the shared route endpoint."""
        if a.end != b.start:
            raise ArithmeticError('A route transition has no common witness')
        lower, incident = (
            (a.signs, (ia, ib)) if a.signs[plane] < 0 else (b.signs, (ib, ia))
        )
        atlas = self.geometry.atlas
        point_scaled = tuple(x * atlas.scale for x in a.end)
        witness = self.face(plane, lower).locate_free(point_scaled)
        key = plane, incident, tuple(atlas.witnesses_nm(witness))
        if key not in self.by_portal:
            raise ArithmeticError('The transition does not cross the reported portal')
        return self.by_portal[key]

    def track(self, path: list[Point]) -> dict:
        """Read the visited pieces and verified transitions in route order."""
        spans = trace(path, self.cuts)
        if spans is None:
            return dict(status='unresolved', parts=[], portals=[], intervals=[])
        ids = [self.part(_interpolate(s.start, s.end, F(1, 2)), s.signs) for s in spans]
        portals = []
        for (a, ia), (b, ib) in pairwise(zip(spans, ids, strict=True)):
            changes = [i for i, (x, y) in enumerate(zip(a.signs, b.signs)) if x != y]
            if changes:
                portals.append(self.portal(changes[0], a, ia, b, ib))
            elif ia != ib:
                raise ArithmeticError('A free segment changes part without a cut')
        return dict(
            status='measured',
            parts=sorted(set(ids)),
            portals=portals,
            intervals=[
                dict(
                    part=i, from_nm=list(map(str, s.start)), to_nm=list(map(str, s.end))
                )
                for i, s in zip(ids, spans, strict=True)
            ],
        )


def _interval_sum(ids, parts) -> Bounds:
    pairs = [_bounds(parts[i]['volume_interval'], 'nm**3') for i in sorted(ids)]
    return sum((v[0] for v in pairs), F(0)), sum((v[1] for v in pairs), F(0))


def coarse_sector(signs: tuple[int, ...], cuts: tuple[Cut, ...], old: tuple) -> str:
    """Read the old two-band sector signs for an arbitrary refined part."""
    by_plane = dict(zip(cuts, signs, strict=True))
    bands = {(-1, -1): 0, (1, -1): 1, (1, 1): 2}
    return ','.join(
        str(bands[by_plane[i, F(lower)], by_plane[i, F(upper)]])
        for i, (lower, upper) in enumerate(old)
    )


def _check_original(arr: Arrangement, prior: dict) -> dict[int, str]:
    public = prior['public']
    original = prior['bands_nm']
    sectors = {
        k: coarse_sector(tuple(p['sector']), arr.cuts, original)
        for k, p in arr.parts.items()
    }
    for key, volume in public['volume_sectors_nm3'].items():
        ids = [k for k, v in sectors.items() if v == key]
        coverage._checked(_interval_sum(ids, arr.parts), volume)
    opens = {sectors[k] for k, p in arr.parts.items() if p['opening_ids']}
    owners = {oid for p in arr.parts.values() for oid in p['opening_ids']}
    if opens != set(public['opening_sectors']) or owners != {public['opening']}:
        raise ArithmeticError('The coarse opening incidence did not reproduce')
    coverage._checked(_interval_sum(arr.parts, arr.parts), public['total_nm3'])
    return sectors


def _core(arr: Arrangement, reference: dict, selected: set[int]) -> dict:
    """Assign each convex piece of a cleared prism without extrapolating its witness."""
    box = Box(_from_record(reference['lower_nm']), _from_record(reference['upper_nm']))
    slabs = [
        sorted({a, b} | {x for axis, x in arr.cuts if axis == i and a < x < b})
        for i, (a, b) in enumerate(zip(box.lower, box.upper))
    ]
    kept = F(0)
    for (a, b), (c, d), (e, f) in product(*(pairwise(edges) for edges in slabs)):
        centre = point(((a + b) / 2, (c + d) / 2, (e + f) / 2))
        if arr.part(centre, _signs(centre, arr.cuts)) in selected:
            kept += (b - a) * (d - c) * (f - e)
    total = F(reference['volume_nm3'])
    if not 0 <= kept <= total:
        raise ArithmeticError('The sliced witnesses fail to partition the prism')
    return dict(covered_nm3=str(kept), total_nm3=str(total), fraction=str(kept / total))


def _measure(arr: Arrangement, chains: dict, prior: dict) -> dict:
    sectors = _check_original(arr, prior)
    c, g = (set(chains[k]['parts']) for k in ('cleft', 'groove'))
    if any(x['status'] != 'measured' for x in chains.values()):
        raise ArithmeticError('The two reserved runs need resolved portal chains')
    if any(sectors[i] == '0,1' for i in g):
        raise ArithmeticError('The groove chain reached the far end of the narrow arm')
    groups = dict(
        cleft_only=c - g,
        groove_only=g - c,
        overlap=c & g,
        outside=set(arr.parts) - c - g,
    )
    parent = _interval_sum(arr.parts, arr.parts)
    measures = {k: _interval_sum(v, arr.parts) for k, v in groups.items()}
    cores = prior['reference']['cores']
    return dict(
        shares={
            k: coverage._pair(coverage.share(v, parent)) for k, v in measures.items()
        },
        volumes_nm3={k: coverage._pair(v) for k, v in measures.items()},
        cores={
            k: _core(arr, cores[k], selected)
            for k, selected in (('cleft', c), ('groove', g))
        },
        pieces={k: sorted(v) for k, v in groups.items()},
        far_narrow_end_nm3=coverage._pair(
            _interval_sum([k for k, v in sectors.items() if v == '0,1'], arr.parts)
        ),
    )


def study(*, refined: bool) -> dict:
    """Replay one section layout through the existing strict partition kernel."""
    course, prior, routes, stations = _inputs()
    if refined:
        for i, label in enumerate(('cleft', 'groove')):
            lo, hi = map(F, prior['bands_nm'][i])
            stations.append((station(routes[label], i, (lo + hi) / 2), NORMALS[i]))
    model: Model = trench.fixture()
    if model.digest != course['reference']['model_sha256'] or any(
        not segment_is_free(model, a, b)
        for path in routes.values()
        for a, b in pairwise(path)
    ):
        raise ArithmeticError('The measured route or source has changed')
    topo, raw = trench._capture(model, 'python')
    before = _state(topo, raw)
    registry = topo.to_records()
    if (
        before != prior['public']['state']
        or prior['public']['parent'] != course['routes']['parent']
    ):
        raise ArithmeticError('The original capture changed')
    arr = Arrangement(topo, stations)
    chains = {label: arr.track(path) for label, path in routes.items()}
    result = _measure(arr, chains, prior)
    if registry != topo.to_records() or _state(topo, raw) != before:
        raise ArithmeticError('Reading the sections changed the captured feature')
    return dict(
        schema='topomt.benchlab.bent-trench-connected-sections/1',
        protocol_sha256=PROTOCOL,
        coverage_sha256=COVERAGE,
        refined=refined,
        planes=arr.records,
        parts=len(arr.parts),
        chains=chains,
        crossed_portals={
            pid: arr.portals[pid]
            for pid in sorted(
                {portal for chain in chains.values() for portal in chain['portals']}
            )
        },
        measures=result,
        state=before,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--refined', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(refined=args.refined))
