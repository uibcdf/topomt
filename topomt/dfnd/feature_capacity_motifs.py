"""Read sampled capacity cores and interior joins on one captured wet parent."""

from collections import defaultdict
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._component_graph import _distances, _incidence
from ._radius_lineage import _events, _interval, _radius_cut
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .feature_volume import _outward
from .identity import _digest
from .point_passage import _path


def _scoped_cut(cut, region_ids, *, from_capture, complete, unplaced):
    return dict(
        probe_radius_nm=cut['probe_radius_nm'],
        result_key=cut['result_key'],
        regions=[r for r in cut['regions'] if r['id'] in region_ids],
        openings=[o for o in cut['openings'] if o['component_id'] in region_ids],
        from_capture=from_capture,
        membership_complete=complete,
        unplaced_region_links=unplaced,
        source_attribution=cut['scientific_attribution'],
    )


def _scoped_events(higher, lower, interval, domain):
    upper_ids = {row['id'] for row in higher[domain]}
    links = [row for row in interval[domain]['links'] if row['larger_id'] in upper_ids]
    events = _events(higher[domain], lower[domain], links)
    if not higher['membership_complete']:
        events.update(complete=False, joins=None, first_seen_ids=None)
    return events


def _project_cut(cut, lower, interval):
    parents = {row['id'] for row in lower['regions']}
    links = interval['regions']['links']
    unplaced = [row for row in links if row['smaller_id'] is None]
    return _scoped_cut(
        cut,
        {row['larger_id'] for row in links if row['smaller_id'] in parents},
        from_capture=False,
        complete=lower['membership_complete'] and not unplaced,
        unplaced=unplaced,
    )


def _join_witnesses(data, events):
    if not events['complete']:
        return None
    graph = data.dfn.region_graph
    links = {row['larger_id']: row for row in events['links']}
    result = []
    for join in events['joins']:
        owner = next(c for c in graph['components'] if c['id'] == join['smaller_id'])
        adjacency, edges, _ = _incidence(graph, owner)
        neighbors = {i: {} for i in adjacency}
        for (a, b), crossing in edges.items():
            neighbors[a][b] = neighbors[b][a] = crossing
        start, *targets = join['larger_ids']
        seeds = set(links[start]['receiving_region_ids'])
        distances = _distances(neighbors, seeds)
        routes = []
        for target in targets:
            ends = set(links[target]['receiving_region_ids'])
            route = _path(neighbors, distances, ends)
            if route is None:
                raise ArithmeticError(
                    'A sampled interior join has no finite witness route'
                )
            routes.append(
                dict(
                    larger_component_ids=[start, target],
                    **route,
                )
            )
        result.append(
            dict(
                smaller_component_id=owner['id'],
                larger_component_ids=list(join['larger_ids']),
                routes=routes,
            )
        )
    return result


def _scoped_interval(higher, lower, interval, data):
    regions = _scoped_events(higher, lower, interval, 'regions')
    openings = _scoped_events(higher, lower, interval, 'openings')
    escapes = None
    if regions['complete']:
        previous = {r['id']: r['opening_ids'] for r in higher['regions']}
        receiving = {r['id']: r['opening_ids'] for r in lower['regions']}
        escapes = [
            dict(
                larger_id=link['larger_id'],
                smaller_id=link['smaller_id'],
                opening_ids=list(receiving[link['smaller_id']]),
            )
            for link in regions['links']
            if not previous[link['larger_id']] and receiving[link['smaller_id']]
        ]
    return dict(
        interval,
        regions=regions,
        openings=openings,
        escapes=escapes,
        join_witnesses=_join_witnesses(data, regions),
    )


def _prominence(birth, join):
    lower = max(F(0), F(birth[0]) - F(join[1]))
    if birth[1] is None:
        return _outward(lower, lower)[0], None
    upper = F(birth[1]) - F(join[0])
    return _outward(lower, upper)


def _sampled_cores(levels, intervals):
    if any(not cut['membership_complete'] for cut in levels):
        return None
    cores: list[dict] = []
    previous: dict[int, list[int]] = {}
    for i, cut in enumerate(levels):
        radius = cut['probe_radius_nm']
        upper = levels[i - 1]['probe_radius_nm'] if i else None
        inherited = defaultdict(list)
        if i:
            for link in intervals[i - 1]['regions']['links']:
                inherited[link['smaller_id']].append(link['larger_id'])
        current = {}
        for region in cut['regions']:
            rid = region['id']
            parents = inherited[rid]
            members = sorted(
                core_id for parent in parents for core_id in previous[parent]
            )
            if not parents:
                members = [len(cores)]
                cores.append(
                    dict(
                        core_id=members[0],
                        first_seen_component_id=rid,
                        first_seen_result_key=cut['result_key'],
                        capacity_interval_nm=(radius, upper),
                        first_join_interval_nm=None,
                        prominence_interval_nm=None,
                    )
                )
            elif len(parents) > 1:
                for core_id in members:
                    core = cores[core_id]
                    if core['first_join_interval_nm'] is None:
                        joined = (radius, upper)
                        core['first_join_interval_nm'] = joined
                        core['prominence_interval_nm'] = _prominence(
                            core['capacity_interval_nm'], joined
                        )
            region['core_ids'] = current[rid] = members
        previous = current
    return cores


@attributed('component_analysis')
def _feature_capacity_motifs(topo, feature, probe_radii, backend):
    data = getattr(topo, 'dfnd', None)
    graph, key = _checked_graph(data)
    _, parent = _parent(data, feature)
    radii = sorted(map(float, puw.get_value(probe_radii, to_unit='nm')))
    base = data.dfn.query.probe_radius
    if radii[0] < base or radii[-1] == base:
        raise ValueError(
            'Use radii at or above the captured probe and include a larger probe'
        )
    _, _, boundary = _incidence(graph, parent)
    openings = _openings(topo, feature, graph, parent, boundary)
    lower = _radius_cut(data)
    selected = _scoped_cut(
        lower, {parent['id']}, from_capture=True, complete=True, unplaced=[]
    )
    levels, intervals = [selected], []
    for radius in radii:
        if radius == base:
            continue
        higher_data = data.at_probe(
            puw.quantity(radius, 'nm'), backend=backend, workers=1
        )
        higher = _radius_cut(higher_data)
        interval = _interval(higher, lower, data, backend)
        scoped = _project_cut(higher, selected, interval)
        intervals.append(_scoped_interval(scoped, selected, interval, data))
        levels.append(scoped)
        data, lower, selected = higher_data, higher, scoped
    levels.reverse()
    intervals.reverse()
    cores = _sampled_cores(levels, intervals)
    capture = topo.dfnd
    network = capture.network
    return dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=parent['id'],
        component_key=parent['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(capture.input_context, 'structure_index', None),
        probe_radius_nm=base,
        method='sampled_probe_capacity',
        status='resolved'
        if cores is not None and all(row['openings']['complete'] for row in intervals)
        else 'unresolved',
        openings=openings,
        levels=levels,
        intervals=intervals,
        cores=cores,
        source_attribution=capture.attribution,
    )
