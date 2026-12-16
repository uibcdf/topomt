"""Audit common spatial sections on different strict DFND meshes."""

import json
from fractions import Fraction as F

from devtools.benchlab import wall_sections
from devtools.benchlab.component_shore_reach import _verified_regions
from devtools.benchlab.dry_banks import _cover
from devtools.benchlab.exposed_walls import LIMIT, _area
from devtools.benchlab.local_exit_reference import (
    ARTIFACTS,
    CASES,
    GROOVE,
    PROTOCOL,
    PROTOCOL_SHA,
    TUBE,
    _checked_bytes,
    model_for,
)
from devtools.benchlab.local_exit_study import _observe_received
from devtools.benchlab.opening_bands import SHIFTS, WIDTH, opening_areas
from devtools.benchlab.opening_shape import _save
from devtools.benchlab.probe_access_volumes import _check_model, _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.swept_component import _dry_support
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd._anchor import locate_anchor

_OBSERVATIONS = 'ace9f188b4ba76ad7ffc8570b05a5bff74306b8882c3fb474c1519e783dbc816'


def _verify_mesh(model, data):
    """Check that the only finite parent owns the entire free part of the hull."""
    _check_model(data, model)
    graph = data.dfn.region_graph
    if len(graph['components']) != 1:
        raise ValueError('Expected one finite component')
    xyz = {a.source_id: a.center for a in model.atoms}
    dry = [
        tuple(sorted(c['atom_indices']))
        for c in graph['cells']
        if not c['region_ids'] and c['rule'] != 'flat'
    ]
    domains = [Tetrahedron(tuple(xyz[i] for i in ids)) for ids in dry]
    proofs = dict(zip(dry, _cover(model, domains), strict=True))
    _dry_support(model, data, coverage=proofs)
    _verified_regions(model, graph)


def _identity(profile):
    """Remove carrier IDs, retaining each observed exit by its physical witness."""
    rows = profile['openings']
    ids = {o['id']: o['reference_witness'] for o in rows}
    if len(ids) != len(rows) or set(ids.values()) != set(range(len(rows))):
        raise ValueError('Expected a bijection with the opening witnesses')
    result = dict(profile)
    # Preserve the original receipt separately, including its producer version.
    result.pop('scientific_attribution', None)
    result['openings'] = {ids[o['id']]: o['witness_nm'] for o in rows}
    result['through_opening_ids'] = [ids[i] for i in profile['through_opening_ids']]
    result['stations'] = []
    for source in profile['stations']:
        row = dict(source)
        for key in ('component_id', 'region_ids', 'candidate_hull_patch_ids'):
            del row[key]
        row['globally_reachable_openings'] = sorted(
            ids[i] for i in source['globally_reachable_openings']
        )
        row['rays'] = [dict(ray) for ray in source['rays']]
        for event in [row, *row['rays']]:
            if event.get('exit_opening_id') is not None:
                event['exit_opening_id'] = ids[event['exit_opening_id']]
        result['stations'].append(row)
    return result


def _check_bands(left, right, label):
    zero = _exact(0)
    for i in left.keys() | right.keys():
        if not agree(_area(left.get(i, zero)), _area(right.get(i, zero))):
            raise ArithmeticError(f'Different opening area at {label}, band {i}')


def _check_areas(left, right):
    """Enforce the area budget per witness and band including omitted zeros."""
    if left.keys() != right.keys():
        raise ValueError('Different opening witnesses')
    for witness, grids in left.items():
        if grids.keys() != right[witness].keys():
            raise ValueError('Different opening grids')
        for grid, bands in grids.items():
            _check_bands(bands, right[witness][grid], f'witness {witness}, {grid}')


def _anchors(model, profiles, axis):
    """Bracket one crossing inside every positive atom–band section."""
    atoms = {a.source_id: a for a in model.atoms}
    anchors = {}
    for shift, rows in profiles.items():
        for band, row in rows.items():
            lo = band * WIDTH + shift - WIDTH / 2
            for site, (a, b) in row['patches'].items():
                atom = atoms[site]
                radius2 = (atom.radius + model.probe) ** 2
                # A verified power cell contains the whole chord. Move off the
                # vertex into its interior, keeping the positive end strict.
                for _ in range(128):
                    mid = point([(x + y) / 2 for x, y in zip(a, b, strict=True)])
                    if _squared(mid, atom.center) > radius2:
                        a = mid
                        if _squared(a, b) <= F(1, 10**18):
                            break
                    else:
                        b = mid
                else:
                    raise ArithmeticError('Unresolved wall chord')
                if (
                    not point_is_free(model, a)
                    or _squared(b, atom.center) > radius2
                    or not all(lo < v[axis] < lo + WIDTH for v in (a, b))
                ):
                    raise ValueError('Invalid bracket in the open band')
                anchors[shift, band, site] = a, b
    return anchors


def _locate(data, anchors):
    """Retain only carriers proven to contain the wall crossing and a free point."""
    graph = data.dfn.region_graph
    (parent,) = graph['components']
    xyz = {
        int(i): point(coords)
        for i, coords in zip(
            data.network.atom_indices_map,
            data.network.atom_coords.tolist(),
            strict=True,
        )
    }
    result = {}
    for key, (a, b) in anchors.items():
        hit = locate_anchor(data, puw.quantity(list(a), 'nm'), backend='python')
        if (
            hit['anchor_nm'] != list(map(str, a))
            or hit['component_id'] != parent['id']
            or not hit['region_ids']
            or sorted(o['id'] for o in hit['openings']) != sorted(parent['opening_ids'])
        ):
            raise ValueError('Unmatched free side of a wall')
        owners = []
        for tid in hit['tetrahedron_ids']:
            ids = tuple(sorted(graph['cells'][tid]['atom_indices']))
            domain = Tetrahedron(tuple(xyz[i] for i in ids))
            if contains(domain, a) and contains(domain, b):
                owners.append(ids)
        if not owners:
            raise ArithmeticError(f'Unresolved carrier at crossing {key}')
        result[key] = sorted(owners)
    return result


def _reconcile_grids(profiles):
    original, shifted = (profiles[s] for s in SHIFTS)

    def inventory(grid):
        walls: dict[int, _Interval] = {}
        for row in grid.values():
            for site, area in row['walls'].items():
                walls[site] = walls.get(site, _exact(0)) + area
        return walls

    left, right = inventory(original), inventory(shifted)
    if left.keys() != right.keys() or any(
        not agree(_area(left[i]), _area(right[i])) for i in left
    ):
        raise ArithmeticError('Different atom wall areas on shifted grid')
    first, second = (
        _sum(r['volume'] for r in grid.values()) for grid in (original, shifted)
    )
    if not agree(first, second) or any(
        a.upper - a.lower > LIMIT for a in (first, second)
    ):
        raise ArithmeticError('Inconsistent center volume on shifted grid')
    for field in ('hull', 'wall', 'contact'):
        a, b = (
            _area(_sum(r[field] for r in grid.values())) for grid in (original, shifted)
        )
        if not agree(a, b):
            raise ArithmeticError(f'Inconsistent {field} on shifted grid')


def _check_hull_bands(areas, profiles):
    """Reconcile the planar patch sum with the independent partition into slabs."""
    for shift, rows in profiles.items():
        grid = 'x shifted' if shift else 'x'
        total: dict[int, _Interval] = {}
        for bands in areas.values():
            for i, a in bands[grid].items():
                total[i] = total.get(i, _exact(0)) + a
        _check_bands(total, {i: r['hull'] for i, r in rows.items()}, f'hull, {grid}')


@attributed('dfnd', route='benchlab', retain=False)
def _compare(case, radius, baseline, alternative=None):
    """Audit a registered transect on the production mesh and an optional alternative."""
    if case not in CASES or case == TUBE or PROTOCOL[case]['axis'] != 'x':
        raise ValueError('Expected a groove or lattice transect')
    model = model_for(case, radius)
    saved = json.loads(_checked_bytes(ARTIFACTS / 'observations.json', _OBSERVATIONS))
    if PROTOCOL_SHA != saved['protocol_sha256']:
        raise ValueError('Changed transect protocol')
    (frozen,) = (p for p in saved['cases'][case] if p['probe_A'] == radius)
    meshes = {}
    openings = []
    inputs = {'baseline': baseline}
    if alternative is not None:
        inputs['alternative'] = alternative
    for label, topo in inputs.items():
        data = topo.dfnd
        _verify_mesh(model, data)
        observed = _observe_received(case, radius, 'python', model, topo, data, model)
        if _identity(observed) != _identity(frozen):
            raise ValueError(f'Changed fixed observations on {label}')
        graph = data.dfn.region_graph
        measured = opening_areas(model, graph, 'x')
        areas = {
            o['reference_witness']: measured[o['id']]['bands']
            for o in observed['openings']
        }
        openings.append(areas)
        meshes[label] = dict(
            wet_nodes=len(graph['nodes']),
            cells=[sorted(c['atom_indices']) for c in graph['cells']],
            flat=[c['tetrahedron_id'] for c in graph['cells'] if c['rule'] == 'flat'],
            wet=[c['tetrahedron_id'] for c in graph['cells'] if c['region_ids']],
            openings=_save(areas),
        )
    if alternative is not None:
        _check_areas(*openings)
    # The atom sections are common to both verified physical domains.
    profiles = (
        wall_sections._passage(case, radius)
        if case == GROOVE
        else wall_sections._profiles(model, baseline.dfnd, 0)
    )
    _reconcile_grids(profiles)
    anchors = _anchors(model, profiles, 0)
    for (label, topo), areas in zip(inputs.items(), openings, strict=True):
        _check_hull_bands(areas, profiles)
        carriers = _locate(topo.dfnd, anchors)
        meshes[label]['carriers'] = [carriers[k] for k in sorted(anchors)]
    return dict(
        model_sha256=model.digest,
        case=case,
        probe_A=radius,
        observations_sha256=_OBSERVATIONS,
        sections=_save(
            {
                s: {
                    i: {k: v for k, v in r.items() if k != 'patches'}
                    for i, r in rows.items()
                }
                for s, rows in profiles.items()
            }
        ),
        anchors=[
            [str(s), i, site, list(map(str, a)), list(map(str, b))]
            for (s, i, site), (a, b) in sorted(anchors.items())
        ],
        meshes=meshes,
    )
