"""Infer yaw and lean for separators meeting two fixed transverse hull sides."""

import argparse
import gzip
import json
from collections import defaultdict
from dataclasses import dataclass, replace
from fractions import Fraction as F
from itertools import combinations, pairwise
from pathlib import Path
from typing import Literal

from devtools.benchlab import displaced_separator as displaced
from devtools.benchlab import inclined_overhang as inclined
from devtools.benchlab import inclined_separator as restricted
from devtools.benchlab import oblique_separator as oblique
from devtools.benchlab import overhang_pass as overhang
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.surface_pass import _read
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt.dfnd.core.probe_regions import ProbeAtlas, cross, sub

INPUT = 'f474e3def1975caae677dd275c0024a61c59216d1b6b8247d3a8cf1651d30e5c'
PROTOCOL = '1d4fbc840cf1e9d94d76b2436e1131310f5e1f9b8a001feaa253569e7c36b2f7'
REFERENCE = 'ed7fbaf0108c8b1033e8fff84767fa925a50bbeaf3c7dc22452015436650ce78'
MIXED_CASES = ('mixed', 'reserved')
DIAGNOSTIC_HEIGHT = F(313, 1024)
DIAGNOSTIC_HALF_WIDTH = F(1, 8192)


@dataclass(frozen=True, order=True)
class Plane:
    """The normalized equation x + yaw*y + lean*z = offset."""

    offset: F
    yaw: F
    lean: F

    def x_at(self, y: F, z: F) -> F:
        return self.offset - self.yaw * y - self.lean * z

    def coordinates(self) -> tuple[F, F, F]:
        transverse = 1 + self.yaw**2
        vertical = 1 + self.lean**2 / transverse
        shift = self.yaw * self.lean / transverse
        return transverse, vertical, shift

    def record(self) -> dict[str, str]:
        return dict(
            x_at_zero_nm=str(self.offset), yaw=str(self.yaw), lean=str(self.lean)
        )


@dataclass(frozen=True)
class _Edge:
    intercept: F
    slope: F
    face: str

    def at(self, z: F) -> F:
        return self.intercept + self.slope * z


def _footprint_bands(domain: Box, plane: Plane, window: tuple[F, F]):
    """Resolve the active hull faces exactly in the chart's transverse coordinate."""
    _, _, shift = plane.coordinates()
    lower = [_Edge(domain.lower[1], shift, 'y_min')]
    upper = [_Edge(domain.upper[1], shift, 'y_max')]
    if plane.yaw:
        x_edges = sorted(
            (
                _Edge(
                    (plane.offset - x) / plane.yaw, shift - plane.lean / plane.yaw, name
                )
                for x, name in ((domain.lower[0], 'x_min'), (domain.upper[0], 'x_max'))
            ),
            key=lambda e: e.intercept,
        )
        lower.append(x_edges[0])
        upper.append(x_edges[1])
    lo, hi = window
    levels = {lo, hi}
    for edge_a, edge_b in (*combinations(lower, 2), *combinations(upper, 2)):
        if edge_a.slope != edge_b.slope:
            z = (edge_b.intercept - edge_a.intercept) / (edge_a.slope - edge_b.slope)
            if lo < z < hi:
                levels.add(z)
    bands = []
    for a, b in pairwise(sorted(levels)):
        z = (a + b) / 2
        left = max(lower, key=lambda e: e.at(z))
        right = min(upper, key=lambda e: e.at(z))
        if any(left.at(h) >= right.at(h) for h in (a, b)):
            raise ArithmeticError('The plane loses its transverse footprint')
        bands.append((a, b, left, right))
    return bands


def _affine_events(circles, left: _Edge, right: _Edge, transverse, vertical):
    def inside(u, z):
        a, b = (
            _exact(edge.intercept) + _exact(edge.slope) * z for edge in (left, right)
        )
        return u.upper >= a.lower and u.lower <= b.upper

    for circle in circles:
        reach = _sqrt(circle.radius2 / vertical, 128)
        for sign in (-1, 1):
            z = _exact(circle.z) + _exact(sign) * reach
            if inside(_exact(circle.y), z):
                yield z, dict(kind='extremum', atoms=[circle.site])
        for edge in (left, right):
            du = edge.at(circle.z) - circle.y
            a = vertical + transverse * edge.slope**2
            b = transverse * edge.slope * du
            disc = b * b - a * (transverse * du * du - circle.radius2)
            if disc >= 0:
                root = _sqrt(disc, 128)
                for sign in (-1, 1) if disc else (1,):
                    z = _exact(circle.z) + (_exact(sign) * root - _exact(b)) / _exact(a)
                    yield (
                        z,
                        dict(kind='edge_contact', atoms=[circle.site], face=edge.face),
                    )
    for a, b in combinations(circles, 2):
        for u, z in overhang._intersections(a, b, transverse, vertical):
            if inside(u, z):
                yield z, dict(kind='circle_intersection', atoms=[a.site, b.site])


def _changing_schedule(circles, plane, footprint, window):
    """Merge exact face changes with conservatively enclosed aperture events."""
    transverse, vertical, _ = plane.coordinates()
    lo, hi = window
    switches = []
    candidates = []
    for i, (a, b, left, right) in enumerate(footprint):
        if i:
            _, _, before_left, before_right = footprint[i - 1]
            switches.append(
                dict(
                    height_nm=str(a),
                    before=[before_left.face, before_right.face],
                    after=[left.face, right.face],
                )
            )
            candidates.append((_exact(a), dict(kind='footprint_switch', atoms=[])))
        candidates.extend(
            (z, row)
            for z, row in _affine_events(circles, left, right, transverse, vertical)
            if a <= z.upper and z.lower <= b
        )
    events, boundary = overhang._group_events(candidates, lo, hi)

    def limits(z):
        left, right = next(
            (left, right) for low, high, left, right in footprint if low <= z <= high
        )
        return left.at(z), right.at(z)

    return dict(
        overhang._sweep_rows(
            circles,
            lo,
            hi,
            events,
            boundary,
            limits,
            transverse,
            vertical,
            'witnesses_u_nm',
        ),
        footprint_switches=switches,
    )


def fixture(name: str) -> tuple[Model, dict, tuple[F, F], Plane]:
    """Move the original four wall sites onto a reserved mixed plane."""
    base, cfg, ends, column = displaced.fixture()
    raw = json.loads(_read('spatial_separator_input_v1.json', INPUT))
    _read('spatial_separator_protocol.md', PROTOCOL)
    if base.source_sha256 != raw['base_input_sha256']:
        raise ValueError('The mixed planes require the frozen displaced wall')
    settings = raw['walls'][name]
    plane = Plane(F(settings['x_at_zero_nm']), F(settings['yaw']), F(settings['lean']))
    atoms = tuple(
        replace(a, center=point((plane.x_at(*a.center[1:]), *a.center[1:])))
        if a.center[0] == column
        else a
        for a in base.atoms
    )
    if not set(base.domain.vertices) <= {a.center for a in atoms} or not all(
        contains(base.domain, a.center) for a in atoms
    ):
        raise ArithmeticError('The mixed wall changed the center hull')
    model = replace(base, atoms=atoms, source_sha256=INPUT)
    low, high = cfg['window_nm']
    if not all(
        segment_is_free(model, point((x, 0, low)), point((x, 0, high))) for x in ends
    ):
        raise ArithmeticError(
            f'A registered witness leaves strict free space in {name}'
        )
    return model, cfg, ends, plane


def _propose(
    sites: list[Atom], ends: tuple[F, F], window: tuple[F, F]
) -> dict[Plane, set[int]]:
    choices: dict[Plane, set[int]] = defaultdict(set)
    for a, b, c in combinations(sites, 3):
        nx, ny, nz = cross(sub(b.center, a.center), sub(c.center, a.center))
        if not nx:
            continue
        yaw, lean = ny / nx, nz / nx
        ax, ay, az = a.center
        plane = Plane(ax + yaw * ay + lean * az, yaw, lean)
        if all(ends[0] < plane.x_at(F(0), z) < ends[1] for z in window):
            choices[plane].update((a.source_id, b.source_id, c.source_id))
    return choices


def _circles(model: Model, plane: Plane, window: tuple[F, F]) -> list[overhang.Circle]:
    _, vertical, shift = plane.coordinates()
    normal2 = 1 + plane.yaw**2 + plane.lean**2
    low, high = window
    circles = []
    for site in model.atoms:
        x, y, z = site.center
        distance = (x - plane.x_at(y, z)) / normal2
        radius2 = (site.radius + model.probe) ** 2 - normal2 * distance**2
        y_projected = y - plane.yaw * distance
        z_projected = z - plane.lean * distance
        if radius2 >= vertical * max(low - z_projected, F(0), z_projected - high) ** 2:
            circles.append(
                overhang.Circle(
                    site.source_id,
                    y_projected + shift * z_projected,
                    z_projected,
                    radius2,
                )
            )
    return circles


def _section(model, atlas, ends, plane: Plane, z: F, gaps: list[F]) -> dict:
    _, _, shift = plane.coordinates()
    y_values = [u - shift * z for u in gaps]
    return inclined._section_membership(
        model, atlas, ends, z, [(plane.x_at(y, z), y) for y in y_values]
    )


def _score(model, atlas, ends, window, plane: Plane, support, follow_face_switches):
    row = dict(plane.record(), support_atoms=sorted(support))
    domain = model.domain
    left, right = domain.lower[1], domain.upper[1]
    stays_on_y = all(
        domain.lower[0] <= plane.x_at(y, z) <= domain.upper[0]
        for y in (left, right)
        for z in window
    )
    if not stays_on_y and not follow_face_switches:
        return dict(row, status='outside_footprint')
    transverse, vertical, shift = plane.coordinates()
    circles = _circles(model, plane, window)
    carrier = [c for c in circles if c.site in support]
    low, high = window
    try:
        footprint = [] if stays_on_y else _footprint_bands(domain, plane, window)
        if footprint:
            _, _, lower, upper = footprint[0]
            base = lower.at(low), upper.at(low)
        else:
            base = left + shift * low, right + shift * low
        gaps = overhang._gap_witnesses(
            carrier,
            low,
            *base,
            transverse,
            height_metric2=vertical,
        )
        if gaps:
            return dict(row, status='open_at_base')
        schedule = (
            _changing_schedule(circles, plane, footprint, window)
            if footprint
            else overhang._sweep_circles(
                circles,
                left,
                right,
                low,
                high,
                metric2=transverse,
                height_metric2=vertical,
                edge_slope=shift,
                witness_field='witnesses_u_nm',
            )
        )
        bands = [
            _section(
                model,
                atlas,
                ends,
                plane,
                F(b['height_nm']),
                list(map(F, b['witnesses_u_nm'])),
            )
            for b in schedule['bands']
        ]
    except (ArithmeticError, ValueError) as error:
        return dict(row, status='unresolved', reason=str(error))
    return dict(
        row,
        status='verified'
        if any(b['through_gap_indices'] for b in bands)
        else 'no_through_band',
        schedule=schedule,
        native_bands=bands,
        closures=list(displaced._reclosures(schedule)),
    )


def select(
    model: Model,
    ends: tuple[F, F],
    window: tuple[F, F],
    *,
    backend: Literal['python', 'rust'],
    follow_face_switches: bool = False,
) -> dict:
    """Retain planes with verified base coverage and sectional passage."""
    sites, atlas, context = restricted._search_context(
        model, ends, window, backend=backend
    )
    proposals = [
        _score(model, atlas, ends, window, plane, support, follow_face_switches)
        for plane, support in sorted(_propose(sites, ends, window).items())
    ]
    return restricted._search_result(proposals, context)


def _contact(
    model: Model, plane: Plane, atoms: tuple[int, int], upper: bool
) -> list[str]:
    """Eliminate the horizontal coordinate between two sphere equations."""
    transverse, vertical, shift = plane.coordinates()
    sites = {a.source_id: a for a in model.atoms}
    a, b = (sites[i] for i in atoms)
    if any(s.center[0] != plane.x_at(*s.center[1:]) for s in (a, b)):
        raise ValueError('Reference contact atoms must lie on the prescribed plane')
    _, dy, dz = sub(b.center, a.center)
    du = dy + shift * dz
    r, s = a.radius + model.probe, b.radius + model.probe
    slope = -vertical * dz / (transverse * du)
    intercept = (transverse * du**2 + vertical * dz**2 + r**2 - s**2) / (
        2 * transverse * du
    )
    aa = transverse * slope**2 + vertical
    bb = transverse * slope * intercept
    cc = transverse * intercept**2 - r**2
    root = _sqrt(bb**2 - aa * cc, 128)
    height = _exact(a.center[2]) + (
        _exact(1 if upper else -1) * root - _exact(bb)
    ) / _exact(aa)
    return [str(height.lower), str(height.upper)]


def reference() -> dict:
    """Certify contact bounds and slab connectivity for both mixed walls."""
    rows = {}
    for name in MIXED_CASES:
        model, cfg, ends, plane = fixture(name)
        width = cfg['slab_half_width_nm']
        heights = cfg['reference_heights_nm']
        rows[name] = dict(
            model_sha256=model.digest,
            plane=plane.record(),
            contacts_nm=[
                _contact(model, plane, pair, upper) for pair, upper in inclined.CONTACTS
            ],
            slabs=[
                displaced._check_volume(
                    overhang._span(model, z - width, z + width), ends, z
                )
                for z in heights
            ],
            diagnostic_slab=displaced._check_volume(
                overhang._span(
                    model,
                    DIAGNOSTIC_HEIGHT - DIAGNOSTIC_HALF_WIDTH,
                    DIAGNOSTIC_HEIGHT + DIAGNOSTIC_HALF_WIDTH,
                ),
                ends,
                DIAGNOSTIC_HEIGHT,
            ),
        )
    return dict(protocol_sha256=PROTOCOL, models=rows)


def read_reference() -> dict:
    """Read the independently checked mixed-wall oracle."""
    return json.loads(
        gzip.decompress(_read('spatial_separator_reference_v1.json.gz', REFERENCE))
    )


def _compare(
    model: Model, cfg: dict, ends: tuple[F, F], plane: Plane, result: dict, ref: dict
) -> dict:
    if (ref['plane'], ref['model_sha256']) != (plane.record(), model.digest):
        raise ValueError('The reference is for another mixed wall')
    for (pair, _), interval in zip(inclined.CONTACTS, ref['contacts_nm'], strict=True):
        if not any(
            inclined._matches(event['height_nm'], interval)
            and any(c['atoms'] == list(pair) for c in event['contributors'])
            for event in result['schedule']['events']
        ):
            raise ArithmeticError(f'The mixed-plane sweep missed a contact of {pair}')
    domain = model.domain
    assert isinstance(domain, Box)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    circles = _circles(model, plane, cfg['window_nm'])
    transverse, vertical, shift = plane.coordinates()

    def compare(slab: dict) -> dict:
        z = F(slab['height_nm'])
        gaps = overhang._gap_witnesses(
            circles,
            z,
            domain.lower[1] + shift * z,
            domain.upper[1] + shift * z,
            transverse,
            height_metric2=vertical,
        )
        row = _section(model, atlas, ends, plane, z, gaps)
        if row['connected'] != slab['connected']:
            raise ArithmeticError(
                'The native section differs from the independent slab'
            )
        return row

    return dict(
        registered=[compare(slab) for slab in ref['slabs']],
        diagnostic=compare(ref['diagnostic_slab']),
    )


def observe(ref: dict, *, backend: Literal['python', 'rust']) -> dict:
    """Infer planes with both angles held out and check the physical transfers."""
    if ref['protocol_sha256'] != PROTOCOL:
        raise ValueError('The mixed-wall reference uses a different protocol')
    cases = {name: fixture(name) for name in MIXED_CASES}
    model, cfg, ends, (nx, ny, c) = oblique.fixture()
    cases['yawed'] = model, cfg, ends, Plane(c / nx, F(ny, nx), F(0))
    model, cfg, ends, (c, lean) = inclined.fixture('reclosing')
    cases['inclined'] = model, cfg, ends, Plane(c, F(0), lean)
    rows = {}
    for name, (model, cfg, ends, plane) in cases.items():
        row = select(model, ends, cfg['window_nm'], backend=backend)
        expected = plane.record()
        physical = next(
            (
                p
                for p in row['selected']
                if all(p[key] == value for key, value in expected.items())
            ),
            None,
        )
        if physical is None:
            raise ArithmeticError(
                f'The search did not verify the reference plane for {name}'
            )
        if name in MIXED_CASES:
            row.update(_compare(model, cfg, ends, plane, physical, ref['models'][name]))
        rows[name] = row
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('reference', 'observe'))
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    _write(
        args.output,
        reference()
        if args.stage == 'reference'
        else observe(read_reference(), backend=args.backend),
    )
