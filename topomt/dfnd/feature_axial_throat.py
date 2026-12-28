"""Measure a straight-chord throat on a captured strict DFND parent."""

from dataclasses import dataclass
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import locate_anchor
from .core.probe_regions import along, cross, dot, sub
from .core.region_volume import _root
from .face_contacts import _checked_graph
from .feature_depth import _parent
from .feature_volume import _outward
from .identity import _digest


@dataclass(frozen=True)
class _ChordSite:
    source_id: int
    parameter: F
    perpendicular2: F
    radius: F

    def clearance(self, parameter: F, length2: F) -> tuple[F, F]:
        lo, hi = _root(
            self.perpendicular2 + length2 * (parameter - self.parameter) ** 2
        )
        return lo - self.radius, hi - self.radius


def _nm(values):
    return [str(v) for v in values]


def _interval_nm(lo, hi):
    return tuple(puw.quantity(v, 'nm') for v in _outward(lo, hi))


def _steric_atoms(network):
    return {
        int(i): (tuple(map(F, xyz)), F(radius))
        for i, xyz, radius in zip(
            network.atom_indices_map,
            network.atom_coords,
            network.atom_radii,
            strict=True,
        )
    }


def _segment_sites(start, end, atoms):
    vector = sub(end, start)
    length2 = dot(vector, vector)
    sites = []
    for i, (position, radius) in atoms.items():
        delta = sub(position, start)
        projection = dot(vector, delta) / length2
        sites.append(
            _ChordSite(
                i, projection, dot(delta, delta) - length2 * projection**2, radius
            )
        )
    return length2, sites


def _opening_axis(data, graph, comp, points, *, backend='auto'):
    endpoints = []
    for oid in comp['opening_ids']:
        opening = graph['openings'][oid - 1]
        patches = {pid: graph['patches'][pid] for pid in opening['patch_ids']}
        triangles = {tuple(patch['atom_indices']) for patch in patches.values()}
        vertices = {atom_id for face in triangles for atom_id in face}
        if not vertices:
            raise ValueError('Strict opening has no carrier vertices')
        center = tuple(
            sum(values) / len(vertices)
            for values in zip(*(points[i] for i in sorted(vertices)), strict=True)
        )
        for point, source in _opening_candidates(center, triangles, points, patches):
            hit = locate_anchor(data, puw.quantity(list(point), 'nm'), backend=backend)
            if hit['component_id'] == comp['id'] and not patches.keys().isdisjoint(
                hit['patch_ids']
            ):
                endpoints.append((point, oid, source))
                break
        else:
            return []
    return sorted(endpoints)


def _opening_candidates(center, triangles, points, patches):
    yield center, 'opening_center'

    def by_distance(point):
        offset = sub(point, center)
        return dot(offset, offset), point

    projections = set()
    for face in triangles:
        a, b, c = (points[i] for i in face)
        normal = cross(sub(b, a), sub(c, a))
        distance = dot(normal, sub(center, a)) / dot(normal, normal)
        projections.add(
            tuple(x - distance * n for x, n in zip(center, normal, strict=True))
        )
    for point in sorted(projections - {center}, key=by_distance):
        yield point, 'projected_opening_center'
    witnesses = {tuple(map(F, patch['witness_nm'])) for patch in patches.values()}
    for point in sorted(witnesses - projections - {center}, key=by_distance):
        yield point, 'patch_witness'


def _band_component(intervals, t):
    merged: list[tuple[F, F]] = []
    for lo, hi in sorted(intervals):
        if lo > hi:
            continue
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return next(((lo, hi) for lo, hi in merged if lo <= t <= hi), None)


def _extent(chord: tuple[tuple[F, ...], tuple[F, ...]], length2, sites, t, comparison):
    inner: list[tuple[F, F]] = []
    outer: list[tuple[F, F]] = []
    for site in sites:
        difference = (site.radius + comparison) ** 2 - site.perpendicular2
        if difference < 0:
            continue
        small, large = _root(difference / length2)
        for parts, half in ((inner, small), (outer, large)):
            parts.append(
                (max(F(0), site.parameter - half), min(F(1), site.parameter + half))
            )
    near, far = _band_component(inner, t), _band_component(outer, t)
    if near is None or far is None:
        return None
    length_lo, length_hi = _root(length2)
    return dict(
        comparison_probe_radius=puw.quantity(float(comparison), 'nm'),
        comparison_probe_radius_nm=str(comparison),
        inner_endpoints_nm=[_nm(along(*chord, p)) for p in near],
        outer_endpoints_nm=[_nm(along(*chord, p)) for p in far],
        length_interval=_interval_nm(
            (near[1] - near[0]) * length_lo, (far[1] - far[0]) * length_hi
        ),
    )


@attributed('component_analysis')
def _feature_axial_throat(data, feature):
    if data is None:
        raise ValueError('A captured DFND shared_faces result is required')
    graph, key = _checked_graph(data)
    _, comp = _parent(data, feature)
    network = data.network
    probe = F(data.dfn.query.probe_radius)
    opening_ids = comp['opening_ids']
    result = dict(
        feature_id=feature.feature_id,
        component_id=comp['id'],
        component_key=comp['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        source_attribution=data.attribution,
        method='straight_opening_chord',
        probe_radius_nm=float(probe),
        opening_ids=list(opening_ids),
        axis_nm=None,
        axis_sources=[],
        candidates_nm=[],
        throat=None,
    )
    if len(opening_ids) != 2:
        return dict(result, status='unavailable', reason='requires_two_openings')
    atoms = _steric_atoms(network)
    points = {i: record[0] for i, record in atoms.items()}
    ends = _opening_axis(data, graph, comp, points)
    if not ends or ends[0][0] == ends[1][0]:
        return dict(result, status='unavailable', reason='opening_centers_unassigned')
    (start, left, left_source), (end, right, right_source) = ends
    result.update(
        opening_ids=[left, right],
        axis_nm=[_nm(start), _nm(end)],
        axis_sources=[left_source, right_source],
    )
    length2, sites = _segment_sites(start, end, atoms)
    minima = [(site, max(F(0), min(F(1), site.parameter))) for site in sites]
    bounds = [(site, t, *site.clearance(t, length2)) for site, t in minima]
    lo, hi = min(r[2] for r in bounds), min(r[3] for r in bounds)
    if hi <= probe:
        return dict(result, status='unavailable', reason='blocked_chord')
    if lo <= probe:
        return dict(result, status='unresolved', reason='uncertain_chord_clearance')
    limiting = [(site, t) for site, t, lower, _ in bounds if lower <= hi]
    candidates = sorted({t for _, t in limiting})
    result['candidates_nm'] = [_nm(along(start, end, t)) for t in candidates]
    endpoint_lower = min(
        site.clearance(t, length2)[0] for site in sites for t in (F(0), F(1))
    )
    if hi >= endpoint_lower:
        return dict(
            result, status='unavailable', reason='no_separated_interior_minimum'
        )
    if len(candidates) > 1:
        return dict(result, status='ambiguous', reason='multiple_axial_minima')
    (t,) = candidates
    extent = _extent((start, end), length2, sites, t, (hi + endpoint_lower) / 2)
    if extent is None:
        return dict(result, status='unresolved', reason='uncertain_axial_extent')
    result['throat'] = dict(
        position_nm=_nm(along(start, end, t)),
        probe_capacity_interval=_interval_nm(lo, hi),
        support_atom_indices=sorted(site.source_id for site, _ in limiting),
        extent=extent,
    )
    return dict(result, status='located', reason=None)
