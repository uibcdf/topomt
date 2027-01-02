"""Explain local pocket selection on the pinned OpenCASTp protein mesh."""

from collections import Counter, defaultdict

from devtools.benchlab.static_molecular_panel import _parents, _xyz, clearance
from devtools.reference_validator.model import Tetrahedron
from devtools.reference_validator.verify.geometry import contains, point_is_free
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.region_graph import _cell_partitions, _probe_atlas


def _provider_roles(result):
    """Recover the chosen depth selection before public labelling."""
    from opencastp._core.components import (  # type: ignore[import-untyped]
        _build_rank_driven_components,
        _geometry_max_rank,
    )

    geometry = result.geometry
    components, outside, depth = _build_rank_driven_components(
        geometry,
        _geometry_max_rank(geometry),
        pocket_definition=result.execution['pocket_definition'],
        _fresh_geometry=True,
    )
    public = {
        frozenset(f['tetrahedron_indices']): f['source_id'] for f in result.features
    }
    if set(public) != {frozenset(group) for group in components.values()}:
        raise ArithmeticError('Replayed selection differs from the published regions')
    kept = {i: name for group, name in public.items() for i in group}
    n = geometry.mesh.n_simplices
    above = {
        i
        for i, rank in enumerate(geometry.simplex_rho_ranks)
        if rank > geometry.base_rank
    }
    if (
        above != kept.keys() | outside
        or kept.keys() & outside
        or outside != {i for i in above if depth[i] == n}
    ):
        raise ArithmeticError('The exterior sink does not explain the selection')
    return [
        kept.get(i, 'exterior' if i in outside else 'base_complex') for i in range(n)
    ]


def _roles_at(points, model, mesh, roles):
    """Read every closed tetrahedron incident to the exact query positions."""
    incident: list[set[str]] = [set() for _ in points]
    for row, role in zip(mesh, roles, strict=True):
        corners = tuple(model.atoms[i].center for i in row)
        bounds = [(min(axis), max(axis)) for axis in zip(*corners, strict=True)]
        for p, hits in zip(points, incident, strict=True):
            if all(lo <= x <= hi for x, (lo, hi) in zip(p, bounds, strict=True)):
                if contains(Tetrahedron(corners), p):
                    hits.add(role)
    return [sorted(group) for group in incident]


def _connector(model, mesh, roles, lookup, names, locator, parents):
    """Test the same three frozen coordinates in each ProtOr comparison."""
    xyz = [
        ['1.2689120', '0.6082272', '0.4890891'],
        ['1.3159719', '0.5589923', '0.2354286'],
        ['1.4965935', '0.4676974', '0.1659826'],
    ]
    path = list(map(_xyz, xyz))
    hits = [locator.locate(p) for p in path]
    owners = [names[lookup.locate(p)[0]] for p in path]
    if any(h['hull'] != 'interior' for h in hits) or owners != [
        parents[h['component_id']] for h in hits
    ]:
        raise ArithmeticError('Connector leaves the hull or has inconsistent ownership')
    return dict(
        points_nm=xyz,
        owners=owners,
        provider_roles=_roles_at(path, model, mesh, roles),
        direct=clearance(model, path[::2]),
        detour=clearance(model, path),
    )


def _ligand_positions(cut, model, mesh, roles, lookup, names, locator, parents):
    """Use the deposited ligand as a set of queries on the protein-only input."""
    points = [_xyz(p['position_nm']) for p in cut['positions']]
    incident = _roles_at(points, model, mesh, roles)
    records = []
    for old, p, hits in zip(cut['positions'], points, incident, strict=True):
        owner = names[lookup.locate(p)[0]] if point_is_free(model, p) else None
        hit = locator.locate(p)
        if (
            not hits
            or owner != parents.get(hit['component_id'])
            or hit['access'] != ('open' if owner else 'excluded')
        ):
            raise ArithmeticError('Unexpected ligand position or ownership')
        records.append(
            dict(
                atom_name=old['atom_name'],
                source_atom_index=old['source_atom_index'],
                owner=owner,
                provider_roles=hits,
            )
        )
    return records


def protein_trace(
    result, topo, model, lookup, assignments, cut, *, connector=False
) -> dict:
    """Locate every strict free piece on the provider mesh in the reference."""
    data = topo.dfnd
    net = data.network
    names = {r['region']: r['feature'] for r in assignments}
    mesh = result.geometry.mesh.simplex_atom_indices
    roles = _provider_roles(result)
    atlas = _probe_atlas(net, model.probe, 'rust')
    locator = _AnchorLookup(data, data.dfn.region_graph, atlas)
    parents = {p['component_id']: p['feature_id'] for p in _parents(topo)}
    counts: Counter = Counter()
    exterior = defaultdict(set)
    reported = defaultdict(set)
    for i, (_, _, _, pieces) in enumerate(_cell_partitions(atlas, mesh)):
        for witness, _ in pieces:
            region = lookup.locate(_xyz(atlas.witnesses_nm(witness)))[0]
            owner = names[region]
            counts[owner] += 1
            if roles[i] == 'base_complex':
                raise ArithmeticError('Found a free piece in the base complex')
            if roles[i] == 'exterior':
                exterior[owner].add(i)
            else:
                reported[owner].add(roles[i])
    if set(counts) != set(names.values()):
        raise ArithmeticError('Missing region on the weighted mesh')
    regions = {
        key: dict(
            free_pieces=counts[key],
            exterior_cells=len(exterior[key]),
            reported=sorted(reported[key]),
        )
        for key in counts
    }
    return dict(
        weighted_tetrahedra=len(roles),
        exterior=roles.count('exterior'),
        retained=sum(len(f['tetrahedron_indices']) for f in result.features),
        base_complex=roles.count('base_complex'),
        regions=regions,
        ligand_positions=_ligand_positions(
            cut, model, mesh, roles, lookup, names, locator, parents
        ),
        connector=(
            _connector(model, mesh, roles, lookup, names, locator, parents)
            if connector
            else None
        ),
    )
