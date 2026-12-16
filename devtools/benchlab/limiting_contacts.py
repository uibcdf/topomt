"""Classify limiting atom contacts of checked wet regions on small hulls."""

from fractions import Fraction as F

from devtools.benchlab.component_shore_reach import _anchor, _verified_regions
from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.shore_bounds import _limit, _region_labels
from devtools.benchlab.shore_reach import _minus
from devtools.benchlab.swept_component import _dry_support
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.edge_volume import _closest, _face_minimum
from devtools.reference_validator.verify.geometry import _squared, contains
from devtools.reference_validator.verify.polytope import (
    _canonical,
    _cross,
    _dimension,
    _dot,
    _face_order,
    _result,
    _vertices,
)
from devtools.reference_validator.verify.power_cells import _check_with_geometry

_KINDS = ('excluded', 'isolated', 'curve', 'patch')


def _physical(atom, probe, x):
    factor = atom.radius / (atom.radius + probe)
    return point([a + factor * (b - a) for a, b in zip(atom.center, x)])


def _power(atom, probe, x):
    return _squared(atom.center, x) - (atom.radius + probe) ** 2


def _at_limit(local, region_id, x):
    """Check a proposed position against the entire local model and its owner."""
    model, cells, labels = local
    x = point(x)
    if not contains(model.domain, x):
        return None
    active = {}
    for atom in model.atoms:
        value = _power(atom, model.probe, x)
        if value < 0:
            return None
        if not value:
            active[atom.source_id] = atom
    # An approach from a tied site can certify contact with a site whose
    # own power cell has no free vertex at all.
    for cell in cells:
        site = cell['atom_id']
        if site in active:
            witness = _limit(cell, active[site], x, labels, region_id)
            if witness:
                return dict(
                    **witness,
                    approach_site=site,
                    contacts_nm={
                        i: _physical(a, model.probe, x) for i, a in active.items()
                    },
                )
    return None


def _minimum(vertices, planes, center, dimension):
    """Project onto a polar-clipped cell or one of its exposed faces."""
    if dimension == 1:
        return _closest(center, *vertices)
    if dimension == 2:
        a, b, c = vertices[:3]
        normal = _cross(_minus(b, a), _minus(c, a))
        order = _face_order(
            vertices, list(range(len(vertices))), _canonical((*normal, F()))
        )
        return _face_minimum(center, tuple(vertices[i] for i in order))
    # The polar inequality excludes the site center from every 3D slice.
    if all(_dot(n, center) <= n[3] for n in planes):
        return center
    faces = _result(vertices, planes)['facets']
    return min(
        (
            _face_minimum(center, tuple(vertices[i] for i in f['vertex_indices']))
            for f in faces
        ),
        key=lambda x: _squared(x, center),
    )


def _section(vertices, planes, center, radius2):
    """Classify a sphere section by its maximal dimension and give one witness."""
    if not vertices:
        return dict(kind='excluded')

    def power(x):
        return _squared(center, x) - radius2

    high = max(vertices, key=power)
    hi = power(high)
    if hi < 0:
        return dict(kind='excluded')
    if hi == 0:
        return dict(kind='isolated', limit_nm=high)
    dim = _dimension(vertices)
    if not dim:
        return dict(kind='excluded')
    low = min(vertices, key=power)
    if power(low) >= 0:
        low = _minimum(vertices, planes, center, dim)
    lo = power(low)
    if lo > 0:
        return dict(kind='excluded')
    if lo == 0:
        return dict(kind='isolated', limit_nm=low)
    # Move inside the relative interior while keeping strictly negative
    # power by convexity. The chord has one and only one crossing.
    t = -lo / (2 * (hi - lo))
    inside = point(
        [
            v + t * (sum(axis) / len(vertices) - v)
            for v, axis in zip(low, zip(*vertices))
        ]
    )
    return dict(kind=_KINDS[dim], chord_nm=(high, inside))


def _local_contacts(local, region_id):
    """Recover the highest-dimensional contact per atom in one wet region."""
    model, cells, labels = local
    atoms = {a.source_id: a for a in model.atoms}
    results: dict[int, dict] = {}
    for cell in cells:
        site = cell['atom_id']
        atom = atoms[site]
        rho2 = (atom.radius + model.probe) ** 2
        for k in cell['free_vertices']:
            v = cell['vertices'][k]
            if labels[v] != region_id:
                continue
            # On the sphere the radial approach condition is linear in x.
            n = _minus(atom.center, v)
            polar = _canonical((*n, _dot(n, atom.center) - rho2))
            planes = (*cell['support_planes'], polar)
            vertices = _vertices(planes, HullLimits())
            power = {x: _power(atom, model.probe, x) for x in vertices}
            for other in cells:
                i = other['atom_id']
                if i in results and results[i]['kind'] == 'patch':
                    continue
                # Equality of powers selects an exposed face, possibly
                # the whole slice, a single point or the empty set.
                tied = (
                    vertices
                    if i == site
                    else tuple(
                        x
                        for x in vertices
                        if power[x] == _power(atoms[i], model.probe, x)
                    )
                )
                section = _section(tied, planes, atom.center, rho2)
                previous = results.get(i, {}).get('kind', 'excluded')
                if _KINDS.index(section['kind']) <= _KINDS.index(previous):
                    continue
                if 'limit_nm' in section:
                    section['contact_nm'] = _physical(
                        atoms[i], model.probe, section['limit_nm']
                    )
                else:
                    section['contact_chord_nm'] = tuple(
                        _physical(atoms[i], model.probe, x) for x in section['chord_nm']
                    )
                results[i] = dict(**section, approach_site=site, approach_nm=v)
    return results


def _whole_hull(model, graph):
    """Reconstruct component labels with all sites and no mesh subdivision."""
    certificate = topology_certificate(model)
    checked, cells = _check_with_geometry(model, certificate)
    anchors = {
        c['id']: _anchor(graph['nodes'][c['region_ids'][0]])
        for c in graph['components']
    }
    if not anchors and not checked['n_components']:
        return model, cells, {}
    _, labels = _region_labels((model, certificate, checked, cells), anchors)
    return model, cells, labels


def _contacts(model, data):
    """Compare local contact dimensions, whole-hull contacts and wall flux."""
    if model.probe <= 0 or any(a.radius <= 0 for a in model.atoms):
        raise ValueError('Expected positive atomic and probe radii')
    if len({a.center for a in model.atoms}) != len(model.atoms):
        raise ValueError('Expected distinct centers')
    _dry_support(model, data)
    graph = data.raw['region_graph']
    regions = _verified_regions(model, graph)
    hull = _whole_hull(model, graph)
    if not graph['components']:
        return {}
    areas = integrate(model, data)
    rows = {}
    for parent in graph['components']:
        cid = parent['id']
        reference = _local_contacts(hull, cid)
        evidence = {i: _local_contacts(regions[i], i) for i in parent['region_ids']}
        mesh = {
            a
            for i in evidence
            for a in graph['cells'][graph['nodes'][i]['tetrahedron_id']]['atom_indices']
        }
        for atom in model.atoms:
            site = atom.source_id
            contacts = {i: r[site] for i, r in evidence.items() if site in r}
            kind = max(
                (r['kind'] for r in contacts.values()),
                key=_KINDS.index,
                default='excluded',
            )
            if reference.get(site, {}).get('kind', 'excluded') != kind:
                raise ArithmeticError('Mesh and whole-hull contact dimensions disagree')
            area = areas[cid]['walls'].get(site, _exact(0))
            if (kind == 'patch' and not area.upper) or (
                kind != 'patch' and area.lower > 0
            ):
                raise ArithmeticError('Contact dimension and wall flux disagree')
            scale = atom.radius / (atom.radius + model.probe)
            rows[cid, site] = dict(
                kind=kind,
                regions=contacts,
                mesh_member=site in mesh,
                wall_area_nm2=area,
                contact_area_nm2=area * _exact(scale**2),
            )
    return rows
