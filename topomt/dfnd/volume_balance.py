"""Partition the strict center volume of one hull by physical exterior access."""

from collections import defaultdict
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from .core.probe_regions import ProbeAtlas
from .core.region_volume import _cell_integrals
from .face_contacts import _checked_graph, _index_passages
from .feature_depth import _parent
from .feature_volume import _measurement, _wet_carriers
from .identity import _digest


def _total(pairs):
    """Add unrounded intervals, reserving exact zero for an empty class."""
    lo = hi = F(0)
    for lower, upper in pairs:
        lo += lower
        hi += upper
    return lo, hi


def _class_volume(pairs):
    bounds = _total(pairs)
    if bounds[1] == 0:
        return dict(
            volume=puw.quantity(0.0, 'nm**3'),
            interval=(puw.quantity(0.0, 'nm**3'), puw.quantity(0.0, 'nm**3')),
            status='exact',
        )
    return _measurement(bounds)


def _check_support(data, graph, cutoff):
    """Reject incomplete component and opening records before assigning access."""
    if (
        graph['domain'] != 'closed_atomic_center_hull'
        or graph['contact'] != 'strict_positive_clearance'
        or len(graph['cells']) != len(data.network.tetra_atoms)
        or cutoff != data.dfn.parameters['reporting']['min_size']
    ):
        raise ValueError('Inconsistent DFND hull or reporting policy')
    passages = _index_passages(graph)
    openings: dict[int, dict[int, str]] = defaultdict(dict)
    for op in graph['openings']:
        if not op['patch_ids'] or op['id'] in openings[op['component_id']]:
            raise ValueError('Invalid DFND exterior opening')
        openings[op['component_id']][op['id']] = op['external_link_key']
    records = {row['id']: row for row in data.raw['wet_components']}
    if len(records) != len(data.raw['wet_components']):
        raise ValueError('Duplicate native wet component')
    for comp in graph['components']:
        cid = comp['id']
        native = records.pop(cid, None)
        links = openings.pop(cid, {})
        if (
            not comp['region_ids']
            or native is None
            or native['component_key'] != comp['component_key']
            or native['region_ids'] != comp['region_ids']
            or native['tetrahedron_ids'] != comp['tetrahedron_ids']
            or native['include_in_compatibility_view']
            != (len(comp['tetrahedron_ids']) >= cutoff)
            or sorted(comp['opening_ids']) != sorted(links)
            or sorted(native['external_link_keys']) != sorted(links.values())
        ):
            raise ValueError('Inconsistent DFND component, opening or filter support')
    if records or openings:
        raise ValueError('Missing DFND component support')
    return passages


def _region_volumes(network, graph, probe):
    """Integrate every wet carrier once, including siblings in different components."""
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, probe)
    cells = graph['cells']
    seen: set[int] = set()
    regions = {}
    for comp in graph['components']:
        for tid, ids, _, members in _wet_carriers(network, graph, comp):
            if tid in seen:
                continue
            seen.add(tid)
            bounds, _ = _cell_integrals(atlas, ids, graph, members)
            regions.update(bounds)
    if seen != {
        i for i, c in enumerate(cells) if c['region_ids']
    } or regions.keys() != set(range(len(graph['nodes']))):
        raise ValueError('Incomplete DFND wet region support')
    return regions


def _passage_support(data, topo):
    """Validate graph support and retain individual crossings for cut experiments."""
    graph, key = _checked_graph(data)
    cutoff = data.dfn.parameters['min_size']
    passages = _check_support(data, graph, cutoff)
    registered = {}
    for feature in topo.values():
        # A mouth carries its parent's component key for navigation.
        if (
            feature.source != 'dfnd'
            or feature.feature_type == 'mouth'
            or not getattr(feature, 'component_key', None)
        ):
            continue
        _, owner = _parent(data, feature)
        if owner['id'] in registered:
            raise ValueError('Ambiguous registered DFND parent')
        registered[owner['id']] = feature.feature_id
    return (graph, key, cutoff, registered), passages


def _checked_parents(data, topo):
    """Bind physical components to the current registry independently of access."""
    return _passage_support(data, topo)[0]


def _reporting(comp, feature_id, cutoff):
    if len(comp['tetrahedron_ids']) < cutoff:
        if feature_id is not None:
            raise ValueError('Registered parent contradicts DFND size filter')
        return 'below_min_size'
    return 'registered' if feature_id is not None else 'unregistered'


@attributed('component_analysis')
def _volume_balance(data, topo):
    graph, key, cutoff, registered = _checked_parents(data, topo)
    network, probe = data.network, data.dfn.query.probe_radius
    regions = _region_volumes(network, graph, probe)
    ocean: list[tuple[F, F]] = []
    enclosed: list[tuple[F, F]] = []
    components = {}
    for comp in graph['components']:
        cid = comp['id']
        pair = _total(regions[r] for r in comp['region_ids'])
        opened = bool(comp['opening_ids'])
        (ocean if opened else enclosed).append(pair)
        feature_id = registered.get(cid)
        components[cid] = dict(
            component_key=comp['component_key'],
            feature_id=feature_id,
            reporting=_reporting(comp, feature_id, cutoff),
            region_ids=list(comp['region_ids']),
            opening_ids=list(comp['opening_ids']),
            access='ocean' if opened else 'enclosed',
            **_measurement(pair),
        )
    return dict(
        method='power_edge_flux',
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        probe_radius=puw.quantity(probe, 'nm'),
        min_size=cutoff,
        fit=_class_volume(regions.values()),
        ocean=_class_volume(ocean),
        enclosed=_class_volume(enclosed),
        components=components,
        source_attribution=data.attribution,
    )
