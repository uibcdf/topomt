"""Native spatial lineage between probe radii on one fixed atomic model."""

from collections import defaultdict
from fractions import Fraction
from functools import cache

from topomt import pyunitwizard as puw

from ._anchor import locate_anchor


def _events(larger, smaller, links):
    """Invert witnessed inclusions to obtain the joins in a sampled cut."""
    if {link['larger_id'] for link in links} != {s['id'] for s in larger} or len(
        links
    ) != len(larger):
        raise ValueError('Each larger-probe component requires one inclusion witness')
    receiving = {s['id'] for s in smaller}
    parents = defaultdict(list)
    for link in links:
        child = link['smaller_id']
        if child is not None:
            if child not in receiving:
                raise ValueError('Inclusion points to an absent component')
            parents[child].append(link['larger_id'])
    complete = all(link['smaller_id'] is not None for link in links)
    joins = [
        dict(smaller_id=i, larger_ids=sorted(parents[i]))
        for i in sorted(parents)
        if len(parents[i]) > 1
    ]
    return dict(
        complete=complete,
        links=links,
        joins=joins if complete else None,
        first_seen_ids=sorted(receiving.difference(parents)) if complete else None,
    )


def _opening_id(location):
    if location['access'] != 'open':
        return None
    incident = set(location['patch_ids'])
    mouths = [
        o['id'] for o in location['openings'] if incident.intersection(o['patch_ids'])
    ]
    return mouths[0] if len(mouths) == 1 else None


def _radius_cut(data):
    """Inventory the original finite wet components and physical openings."""
    graph = data.dfn.region_graph
    cells = {c['tetrahedron_id']: c for c in graph['cells']}
    if not any(c['rule'] != 'flat' for c in cells.values()):
        raise ValueError('The probe-radius tree requires a full-dimensional hull')
    regions, openings = [], []
    for region in graph['components']:
        node = graph['nodes'][region['region_ids'][0]]
        regions.append(
            dict(
                id=region['id'],
                region_ids=list(region['region_ids']),
                opening_ids=list(region['opening_ids']),
                witness_region_id=node['id'],
                witness_atom_indices=list(
                    cells[node['tetrahedron_id']]['atom_indices']
                ),
                witness_nm=list(node['witness_nm']),
            )
        )
    for mouth in graph['openings']:
        patch = graph['patches'][mouth['patch_ids'][0]]
        openings.append(
            dict(
                id=mouth['id'],
                component_id=mouth['component_id'],
                patch_ids=list(mouth['patch_ids']),
                witness_patch_id=patch['id'],
                witness_atom_indices=list(patch['atom_indices']),
                witness_nm=list(patch['witness_nm']),
            )
        )
    return dict(
        probe_radius_nm=data.dfn.query.probe_radius,
        result_key=data.dfn.parameters['result_key'],
        regions=regions,
        openings=openings,
        scientific_attribution=data.attribution,
    )


def _interval(larger, smaller, data, backend, *, locator=None):
    """Prove sampled inclusions by locating high-probe witnesses below."""
    if locator is None:
        locator = locate_anchor

    @cache
    def locate(witness):
        point = puw.quantity([Fraction(x) for x in witness], 'nm')
        location = locator(data, point, backend=backend)
        if location['access'] in ('excluded', 'outside'):
            raise ValueError(
                f'A free witness at {larger["probe_radius_nm"]} nm disappeared at '
                f'{smaller["probe_radius_nm"]} nm at position {witness} nm'
            )
        return location

    def links(entries, on_boundary):
        result = []
        for item in entries:
            location = locate(tuple(item['witness_nm']))
            target = location['component_id']
            if on_boundary:
                if location['hull'] not in ('boundary', 'unresolved'):
                    raise ValueError('A hull opening witness left the fixed boundary')
                target = _opening_id(location)
            record = dict(
                larger_id=item['id'],
                smaller_id=target,
                receiving_region_ids=location['region_ids'],
                receiving_patch_ids=location['patch_ids'],
            )
            if target is None:
                record['reason'] = location.get(
                    'reason', 'No unique receiving component or opening'
                )
            result.append(record)
        return result

    regions = _events(
        larger['regions'], smaller['regions'], links(larger['regions'], False)
    )
    openings = _events(
        larger['openings'], smaller['openings'], links(larger['openings'], True)
    )
    region_map = {r['larger_id']: r['smaller_id'] for r in regions['links']}
    old_owner = {o['id']: o['component_id'] for o in larger['openings']}
    new_owner = {o['id']: o['component_id'] for o in smaller['openings']}
    for link in openings['links']:
        expected = region_map[old_owner[link['larger_id']]]
        if (
            link['smaller_id'] is not None
            and expected is not None
            and new_owner[link['smaller_id']] != expected
        ):
            raise ValueError(
                'A hull opening and its finite region give incompatible inclusion witnesses'
            )
    return dict(
        larger_probe_nm=larger['probe_radius_nm'],
        smaller_probe_nm=smaller['probe_radius_nm'],
        larger_result_key=larger['result_key'],
        smaller_result_key=smaller['result_key'],
        intermediate_topology='unmeasured',
        regions=regions,
        openings=openings,
    )
