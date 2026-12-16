"""Check wall patches and integrate fixed bands of one finite component."""

from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F

from devtools.benchlab.exposed_walls import LIMIT, _area, _face_terms, _plane
from devtools.benchlab.helical_clipped import check_cell
from devtools.benchlab.junction_profiles import _clipped_power_cells
from devtools.benchlab.limiting_contacts import _section
from devtools.benchlab.opening_bands import SHIFTS, WIDTH
from devtools.benchlab.passage_banks import _receive
from devtools.benchlab.probe_access_volumes import (
    _check_model,
    _clip,
    _domain,
    _faces_and_volume,
    _sum,
)
from devtools.benchlab.regional_volumes import agree
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import HullDomain, encode_point, point
from devtools.reference_validator.power_cells import _assemble
from devtools.reference_validator.power_contracts import bounding_box, domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.edge_volume import _closest, triangle_flux
from devtools.reference_validator.verify.geometry import _squared, volume
from devtools.reference_validator.verify.polytope import _canonical, _vertices
from devtools.reference_validator.verify.power_cells import (
    _check_with_geometry,
    _power_forms,
)
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas


def _prepare(model, data):
    """Propose cells by clipping and submit the complete proof to the checker."""
    _check_model(data, model)
    graph = data.dfn.region_graph
    if len(graph['components']) != 1:
        raise ValueError('Expected one finite component')
    if not isinstance(model.domain, HullDomain) or model.probe <= 0:
        raise ValueError('Expected a verified center hull and positive probe')
    if len({a.center for a in model.atoms}) != len(model.atoms) or any(
        a.radius <= 0 for a in model.atoms
    ):
        raise ValueError('Expected distinct sites with positive radii')
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    scale = atlas.scale
    box = _domain(replace(model, domain=bounding_box(model)), scale, None)
    planes = [(p[:3], p[3] * scale) for p in domain_planes(model)]
    forms = _power_forms(model)
    inventory = {}
    raw = {}
    for i, piece in _clipped_power_cells(atlas, box):
        atom = model.atoms[i]
        site = atom.source_id
        raw[site] = _clip(piece, planes)
        vertices = tuple(
            sorted(
                {
                    point([F(v, p[3] * scale) for v in p[:3]])
                    for face in raw[site]
                    for p in face
                }
            )
        )
        support, edges = check_cell(model, atom, forms, vertices)

        def free(x):
            return _squared(x, atom.center) > (atom.radius + model.probe) ** 2

        inventory[site] = dict(
            atom_id=site,
            support=support,
            vertices=list(map(encode_point, vertices)),
            edges=[list(edge) for edge in edges],
            free_vertices=[j for j, x in enumerate(vertices) if free(x)],
            free_edges=[
                [j, k]
                for j, k in edges
                if free(_closest(atom.center, vertices[j], vertices[k]))
            ],
        )
    proof = _assemble(model, [inventory[k] for k in sorted(inventory)])
    checked, cells = _check_with_geometry(model, proof)
    if checked['n_components'] != 1 or checked['n_boundary_patches'] != len(
        graph['openings']
    ):
        raise ArithmeticError('Reference and strict passage topology differ')
    return scale, raw, {cell['atom_id']: cell for cell in cells}


def _cuts(axis, lo):
    return tuple(
        _canonical((*[F(sign if i == axis else 0) for i in range(3)], offset))
        for sign, offset in ((-1, -lo), (1, lo + WIDTH))
    )


def _empty():
    return dict(volume=_exact(0), hull=_exact(0), walls={}, patches={})


def _piece(atom, probe, faces, planes, axis, hi):
    radius = atom.radius + probe
    amount = wall = opening = next_opening = _exact(0)
    for face in faces:
        for j in range(1, len(face) - 1):
            tri = face[0], face[j], face[j + 1]
            if all(_squared(x, atom.center) <= radius**2 for x in tri):
                continue
            part = triangle_flux(atom.center, radius, tri, 256)
            terms = _face_terms(atom.center, radius, tri, part, planes)
            if terms is None:
                continue
            aperture, delta = terms
            amount += part
            wall += delta
            if all(x[axis] == hi for x in tri):
                next_opening += aperture
            else:
                opening += aperture
    return amount, _area(wall), opening, next_opening


def _partition(model, axis, shift, prepared):
    scale, raw, cells = prepared
    hull_planes = {_plane(p[:3], p[3]) for p in domain_planes(model)}
    rows: dict[int, dict] = defaultdict(_empty)
    covered = F()
    ratios = {
        a.source_id: _exact((a.radius / (a.radius + model.probe)) ** 2)
        for a in model.atoms
    }
    for atom in model.atoms:
        site = atom.source_id
        cell = cells[site]
        indices = [(v[axis] + WIDTH / 2 - shift) // WIDTH for v in cell['vertices']]
        for band in range(min(indices), max(indices) + 1):
            lo = band * WIDTH + shift - WIDTH / 2
            planes = _cuts(axis, lo)
            piece = _clip(raw[site], [(p[:3], p[3] * scale) for p in planes])
            faces, size = _faces_and_volume(piece, scale)
            if not size:
                continue
            covered += size
            if not cell['free_vertices']:
                continue
            # The spherical wall has positive area exactly when it crosses
            # the interior of this full-dimensional power cell in the band.
            support = cell['support_planes'] + planes
            vertices = _vertices(support, HullLimits())
            if set(vertices) != {x for face in faces for x in face}:
                raise ArithmeticError(
                    'Clipped vertices differ from the checked section'
                )
            proof = _section(
                vertices, support, atom.center, (atom.radius + model.probe) ** 2
            )
            amount, wall, opening, after = _piece(
                atom, model.probe, faces, hull_planes, axis, lo + WIDTH
            )
            row = rows[band]
            row['volume'] += amount.clip(F(), size)
            row['hull'] += opening
            if after.upper:
                rows[band + 1]['hull'] += after
            if proof['kind'] == 'patch':
                if wall.lower <= 0:
                    raise ArithmeticError('Unresolved area for a certified patch')
                row['patches'][site] = proof['chord_nm']
                row['walls'][site] = wall
            elif wall.lower > 0:
                raise ArithmeticError('Positive wall without a patch')
    if covered != volume(model.domain):
        raise ArithmeticError('Bands do not cover the exact hull volume')
    for row in rows.values():
        row['wall'] = _area(_sum(row['walls'].values()))
        row['contact'] = _area(_sum(v * ratios[i] for i, v in row['walls'].items()))
        row['hull'] = _area(row['hull'])
        if row['volume'].upper - row['volume'].lower > LIMIT:
            raise ArithmeticError('Unresolved section volume')
    return dict(sorted(rows.items()))


@attributed('geometry', route='benchlab', retain=False)
def _profiles(model, data, axis):
    if type(axis) is not int or axis not in range(3):
        raise ValueError('Expected an axis index')
    prepared = _prepare(model, data)
    return {s: _partition(model, axis, s, prepared) for s in SHIFTS}


def _reconcile(rows, expected_volume, expected_walls, expected_openings):
    """Require conservation before comparing the shapes of the two profiles."""
    amount = _sum(r['volume'] for r in rows.values())
    if not agree(amount, expected_volume) or amount.upper - amount.lower > LIMIT:
        raise ArithmeticError('Band volume differs from the uncut integral')
    zero = _exact(0)
    for i in set(expected_walls).union(*(r['walls'] for r in rows.values())):
        total = _area(_sum(r['walls'].get(i, zero) for r in rows.values()))
        if not agree(total, expected_walls.get(i, zero)):
            raise ArithmeticError('Band area differs from the uncut atom wall')
    for i in rows.keys() | expected_openings.keys():
        if not agree(rows.get(i, {}).get('hull', zero), expected_openings.get(i, zero)):
            raise ArithmeticError('Hull area differs from the opening bands')


def _interval(values):
    return _Interval(*map(F, values))


def _passage(case, radius):
    """Bind the two profiles to the frozen wall, volume and opening receipts."""
    model, data, source, parent = _receive(case, radius, 'python')
    axis = source['axes'][0]
    profiles = _profiles(model, data, 'xyz'.index(axis))
    walls = {int(k): _interval(v) for k, v in parent['atoms'].items()}
    for shift, rows in profiles.items():
        key = axis + (' shifted' if shift else '')
        apertures: dict[int, _Interval] = {}
        for mouth in parent['mouths'].values():
            for i, value in mouth['bands'][key].items():
                apertures[int(i)] = apertures.get(int(i), _exact(0)) + _interval(value)
        _reconcile(rows, _interval(parent['moments'][0]), walls, apertures)
        for field in ('wall', 'hull'):
            if not agree(
                _area(_sum(r[field] for r in rows.values())), _interval(parent[field])
            ):
                raise ArithmeticError('Band areas differ from the uncut surface')
    return profiles
