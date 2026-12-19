"""Follow a fixed center across probe radii in one strict atomic-center hull."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import locate_anchor
from ._component_graph import _distances
from .api import _topography_from_dfnd_result
from .core.region_volume import _root
from .feature_depth import _openings
from .feature_volume import _outward
from .identity import _digest
from .mouth_profile import _crossing_kernel
from .volume_balance import _checked_parents, _reporting


def _fit_limit(network, position):
    """Bound the signed all-atom clearance before outward float conversion."""
    point = tuple(map(F, position))
    low = high = None
    for xyz, radius in zip(network.atom_coords, network.atom_radii, strict=True):
        squared = sum((p - F(a)) ** 2 for p, a in zip(point, xyz, strict=True))
        lo, hi = _root(squared)
        if lo * lo == squared:
            hi = lo
        radius = F(radius)
        low = lo - radius if low is None else min(low, lo - radius)
        high = hi - radius if high is None else min(high, hi - radius)
    if low is None or high is None:
        raise ValueError('A probe fit limit requires at least one atom')
    return tuple(puw.quantity(x, 'nm') for x in _outward(low, high))


def _sample(topo, position, backend, *, from_capture, checked=None):
    data = topo.dfnd
    graph, key, cutoff, registered = checked or _checked_parents(data, topo)
    hit = locate_anchor(data, position, backend=backend)
    cid = hit['component_id']
    row = dict(
        probe_radius=puw.quantity(data.dfn.query.probe_radius, 'nm'),
        result_key=key,
        from_capture=from_capture,
        fit=hit['fit'],
        access=hit['access'],
        reason=hit.get('reason'),
        tetrahedron_ids=hit['tetrahedron_ids'],
        region_ids=hit['region_ids'],
        patch_ids=hit['patch_ids'],
        component_id=cid,
        component_key=None,
        feature_id=None,
        feature_type=None,
        reporting=None,
        openings=None,
        source_attribution=data.attribution,
    )
    if cid is not None:
        comp = graph['components'][cid - 1]
        if comp['id'] != cid or not set(hit['region_ids']) <= set(comp['region_ids']):
            raise ValueError('Point and DFND component owners disagree')
        fid = registered.get(cid)
        feature = topo[fid] if fid is not None else None
        neighbors, boundary = _crossing_kernel(graph, comp)
        if _distances(neighbors, {hit['region_ids'][0]}).keys() != neighbors.keys():
            raise ValueError('The assigned DFND component is disconnected')
        openings = _openings(topo, feature, graph, comp, boundary)
        if {i: o['patch_ids'] for i, o in openings.items()} != {
            o['id']: o['patch_ids'] for o in hit['openings']
        }:
            raise ValueError('Point and DFND opening owners disagree')
        row.update(
            component_key=comp['component_key'],
            feature_id=fid,
            feature_type=feature.feature_type if feature is not None else None,
            reporting=_reporting(comp, fid, cutoff),
            openings=openings,
        )
    return row, hit['anchor_nm'], hit['hull']


def _escape(samples, hull):
    """Bracket the loss of all exits only with a surviving free center."""
    last_open = first_enclosed = None
    excluded = False
    for row in samples:
        access = row['access']
        if (excluded and row['fit'] == 'free') or (
            first_enclosed is not None and access == 'open'
        ):
            raise ValueError('Increasing probe radii violate strict free-set nesting')
        if access == 'open':
            last_open = row['probe_radius']
        elif access == 'enclosed' and first_enclosed is None:
            first_enclosed = row['probe_radius']
        if row['fit'] != 'free':
            excluded = True

    if hull == 'outside':
        status = 'outside'
    elif last_open is not None:
        status = 'bracketed' if first_enclosed is not None else 'lower_bound_only'
    else:
        status = 'upper_bound_only' if first_enclosed is not None else 'unresolved'
    return dict(status=status, largest_open=last_open, smallest_enclosed=first_enclosed)


@attributed('component_analysis')
def _probe_access_profile(topo, position, probe_radii, backend):
    data = getattr(topo, 'dfnd', None)
    if data is None or data.dfn.query.connectivity_policy != 'shared_faces':
        raise ValueError('A captured DFND shared_faces result is required')
    base = data.dfn.query.probe_radius
    radii = (
        [base]
        if probe_radii is None
        else sorted(map(float, puw.get_value(probe_radii, to_unit='nm')))
    )
    if base not in radii:
        _checked_parents(data, topo)
    samples: list[dict] = []
    anchor = hull = None
    for radius in radii:
        current = topo
        if radius != base:
            # Use the same network as at_probe, retaining the full result
            # for the public adapter before it is reduced to DFNDData.
            result = data.network.get_topography(
                query=data.dfn.query.replace(probe_radius=radius),
                min_size=data.dfn.parameters['min_size'],
                backend=backend,
                workers=1,
            )
            current = _topography_from_dfnd_result(None, data.network, result)
        row, point, domain = _sample(
            current, position, backend, from_capture=radius == base
        )
        if samples and (point != anchor or hull != domain):
            raise ValueError('A fixed position changed coordinates or hull membership')
        anchor, hull = point, domain
        samples.append(row)
    fit_limit = _fit_limit(data.network, anchor)
    escape = _escape(samples, hull)
    start = escape['smallest_enclosed']
    # A larger probe cannot open a new path. The fixed center stays free
    # strictly below the lower clearance bound, even between samples.
    interval = (
        (start, fit_limit[0]) if start is not None and start < fit_limit[0] else None
    )
    return dict(
        structure_index=getattr(data.input_context, 'structure_index', None),
        mesh_key=_digest(
            'mesh', (data.network.substrate_key, data.network.tetra_atoms)
        ),
        result_key=data.dfn.parameters['result_key'],
        min_size=data.dfn.parameters['min_size'],
        position_nm=anchor,
        hull=hull,
        fit_limit_interval=fit_limit,
        enclosed_interval=interval,
        escape=escape,
        samples=samples,
        source_attribution=data.attribution,
    )
