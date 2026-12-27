"""Bound the atoms limiting expansion along a strict parent traversal."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise

from topomt._ackredit import attributed
from topomt.tools.features.common.extent import _total
from topomt.topography.route_profile import FeatureRouteProfile

from ._channel_geometry import _compare_clearance
from ._route_envelope import _envelope, _rational, _side, _UnresolvedEvents
from .core.probe_regions import along, cross, dot, sub
from .core.region_volume import _root
from .core.separator_events import _interval
from .feature_axial_throat import _segment_sites, _steric_atoms
from .feature_route_access import _length
from .feature_route_clearance import _feature_route_clearance


def _runs(route):
    """Discard forward subdivisions while retaining bends and reversals."""
    keep: list[tuple[F, ...]] = []
    for point in route:
        p = tuple(map(F, point))
        if len(keep) >= 2:
            u, v = sub(keep[-1], keep[-2]), sub(p, keep[-1])
            if dot(u, v) > 0 and not any(cross(u, v)):
                keep.pop()
        keep.append(p)
    return keep


def _scale(interval, lower, upper):
    return interval[0] * lower, interval[1] * upper


def _station(a, b, offset, length, length2, site, key):
    lo, hi = _interval(key)
    xyz = along(a, b, lo), along(a, b, hi)
    low = max(lo, min(hi, site.parameter))
    high = max((lo, hi), key=lambda t: abs(t - site.parameter))
    near = site.perpendicular2 + length2 * (low - site.parameter) ** 2
    far = site.perpendicular2 + length2 * (high - site.parameter) ** 2
    lower = _root(near)[0]
    upper, next_upper = _root(far)
    if upper**2 != far:
        upper = next_upper
    return dict(
        position_nm=xyz[0] if lo == hi else None,
        position_bounds_nm=tuple((min(v), max(v)) for v in zip(*xyz)),
        arc_nm=_total([offset, _scale(length, lo, hi)]),
        clearance_nm=(lower - site.radius, upper - site.radius),
        candidate=(site.radius, near) if lo == hi else None,
        ids=set(),
    )


def _minimum(lo, hi, projection):
    if _side(lo, projection) >= 0:
        return lo
    if _side(hi, projection) <= 0:
        return hi
    return _rational(projection)


def _measure(route, atoms):
    offset = (F(0), F(0))
    stations: dict[tuple, dict] = {}
    spans = []
    for segment, (a, b) in enumerate(pairwise(_runs(route))):
        length2, sites = _segment_sites(a, b, atoms)
        length = _length(sub(b, a))
        by_id = {s.source_id: s for s in sites}
        for lo, hi, ids in _envelope(length2, sites):
            site = by_id[ids[0]]
            minimum = _minimum(lo, hi, site.parameter)
            arcs = []
            for t in (lo, minimum, hi):
                parameter = (segment + t[0], *t[1:])
                if parameter not in stations:
                    stations[parameter] = _station(
                        a, b, offset, length, length2, site, t
                    )
                stations[parameter]['ids'].update(ids)
                arcs.append(stations[parameter]['arc_nm'])
            if lo != hi:
                x, y = _interval(lo)
                u, v = _interval(hi)
                spans.append(
                    dict(
                        atom_indices=ids,
                        start_nm=arcs[0],
                        end_nm=arcs[2],
                        length_nm=_scale(length, u - y, v - x),
                        closest_nm=arcs[1],
                    )
                )
        offset = _total([offset, length])

    # A global minimum of the lower envelope must minimize at least one
    # individual distance on its whole leg. Its parameter is rational.
    best = None
    for p in stations.values():
        value = p['candidate']
        if value is not None and (best is None or _compare_clearance(value, best) > 0):
            best = value
    ordered = []
    for p in stations.values():
        value = p.pop('candidate')
        ordered.append(
            dict(
                atom_indices=tuple(sorted(p.pop('ids'))),
                **p,
                limiting=value is not None and _compare_clearance(value, best) == 0,
            )
        )
    return dict(
        length_nm=offset,
        spans=spans,
        stations=ordered,
        by_atom_nm=_lengths(ordered, spans),
    )


def _lengths(stations, spans):
    """Split a tied length once. An isolated contributor has zero length."""
    lengths = defaultdict(list)
    for span in spans:
        ids = span['atom_indices']
        share = _scale(span['length_nm'], F(1, len(ids)), F(1, len(ids)))
        for i in ids:
            lengths[i].append(share)
    atoms = sorted({i for p in stations for i in p['atom_indices']})
    return {i: _total(lengths[i]) for i in atoms}


@attributed('component_analysis')
def _prepare(topo, feature_id, positions, objective):
    data = getattr(topo, 'dfnd', None)
    context = topo.input_context
    if (
        context is None
        or data is None
        or data.input_context is None
        or context.source_id != data.input_context.source_id
        or tuple(context.atom_indices) != tuple(data.network.atom_indices_map)
    ):
        raise ValueError('Expected the original DFND source and atom map')
    binding = getattr(data.network, '_wall_sites', None)
    if binding is not None and (
        binding.source_id != context.source_id
        or binding.indices != tuple(context.atom_indices)
    ):
        raise ValueError('The site assignment belongs to another input')
    clearance = _feature_route_clearance(
        data, topo.get_feature_by_id(feature_id), positions
    )
    geometry = None
    if clearance['status'] == 'measured':
        try:
            geometry = _measure(positions, _steric_atoms(data.network))
        except _UnresolvedEvents:
            # Clearance on the whole path is still available. Never combine
            # two events just because their numerical enclosures overlap.
            pass
    return FeatureRouteProfile(context, objective, clearance, geometry, binding)
