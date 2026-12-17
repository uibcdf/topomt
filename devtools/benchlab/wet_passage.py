"""Check registered first exits against the BenchLab walk on the same DFN."""

from collections import defaultdict
from math import isclose

from devtools.benchlab.junction_walk import analyze_network
from devtools.reference_validator.model import Model


def _crossings(graph, comp):
    """Rebuild each seam once from its incident patches, retaining parallel edges."""
    ids = set(comp['region_ids'])
    openings = {
        o['id']: o for o in graph['openings'] if o['component_id'] == comp['id']
    }
    boundary = {i: o for o, item in openings.items() for i in item['patch_ids']}
    edges, exits = [], []
    pieces = defaultdict(list)
    for patch in graph['patches']:
        regions = patch['region_ids']
        if ids.isdisjoint(regions):
            continue
        if not ids.issuperset(regions):
            raise ValueError('Patch crosses distinct components')
        if patch['on_hull']:
            (v,) = regions
            exits.append((v, boundary[patch['id']]))
        elif len(regions) == 2:
            edges.append(tuple(regions))
        elif len(regions) == 1 and patch.get('seam_ids'):
            for sid in patch['seam_ids']:
                pieces[sid].append((patch['id'], regions[0]))
        else:
            raise ValueError('Incomplete interior crossing')
    for seam in graph['seams']:
        if ids.isdisjoint(seam['region_ids']):
            continue
        parts = pieces.pop(seam['id'], [])
        if (
            len(parts) != 2
            or {p for p, _ in parts} != set(seam['patch_ids'])
            or {v for _, v in parts} != set(seam['region_ids'])
        ):
            raise ValueError('Inconsistent seam support')
        edges.append((parts[0][1], parts[1][1]))
    if (
        pieces
        or len(exits) != len(boundary)
        or set(openings) != set(comp['opening_ids'])
    ):
        raise ValueError('Unmatched seam or opening')
    return edges, exits


def check_passage(
    public: list[dict], graph: dict, model: Model, n_mouths: int = 3
) -> dict:
    """Test all public hop counts and first exits on the original finite graph."""
    (channel,) = [p for p in public if p['type'] == 'channel']
    (comp,) = [
        c for c in graph['components'] if c['component_key'] == channel['source_id']
    ]
    field = channel.get('passage')
    mouths = {o['mouth_id']: o['id'] for o in channel['openings']}
    if not field or (
        field['feature_id'] != channel['id']
        or field['component_id'] != comp['id']
        or field['component_key'] != comp['component_key']
        or field['result_key'] != channel['result_key']
        or field['probe_radius_nm'] != float(model.probe)
        or field['distance_unit'] != 'interior_crossings'
        or field['jump_rule'] != 'uniform_per_free_crossing'
        or field['mouths'] != mouths
        or set(mouths) != set(channel['children'])
        or len(mouths) != n_mouths
    ):
        raise ValueError('Mouth profile identity or exit set differs')

    edges, exits = _crossings(graph, comp)
    walk = analyze_network(edges, exits)
    ids = walk['fine']['ids']
    neighbors: dict[int, set[int]] = {v: set() for v in ids}
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    regions = {r['id']: r for r in field['regions']}
    if (
        sorted(regions) != ids
        or len(field['regions']) != len(ids)
        or ids != channel['region_ids']
    ):
        raise ValueError('Channel profile dropped or duplicated a region')
    for i, v in enumerate(ids):
        node = graph['nodes'][v]
        row = regions[v]
        if (
            node['tetrahedron_id'] != row['tetrahedron_id']
            or node['witness_nm'] != row['witness_nm']
            or row['mouths'].keys() != mouths.keys()
        ):
            raise ValueError(f'Changed support or mouth set in region {v}')
        for mid, oid in mouths.items():
            route = row['mouths'][mid]
            # Check the shortest-path equation locally, without a second BFS.
            expected = (
                0
                if (v, oid) in exits
                else 1
                + min(regions[u]['mouths'][mid]['distance_hops'] for u in neighbors[v])
            )
            q = walk['fine']['q'][i][walk['openings'].index(oid)]
            if route['distance_hops'] != expected or not isclose(
                route['first_exit_probability'], q, abs_tol=1e-11, rel_tol=0
            ):
                raise ValueError(f'Passage mismatch at region {v} and mouth {mid}')
    return dict(
        regions=len(ids),
        region_mouth_pairs=len(ids) * len(mouths),
        interior_crossings=len(edges),
        absorbing_patches=len(exits),
        propagation_steps=walk['fine']['propagation_steps'],
    )
