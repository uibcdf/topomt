"""Check atom roles in two bounded sections of captured wet components."""

import argparse
from collections import defaultdict
from dataclasses import asdict, replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import partly_covered_groove as roof
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.bent_course_recovery import _receive
from devtools.benchlab.folded_course_transfer import ROOT, _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_profiles import _box, _can_overlap
from devtools.benchlab.limiting_contacts import _section
from devtools.benchlab.parent_shape_observations import _reference
from devtools.benchlab.probe_access_volumes import (
    _check_model,
    _clip,
    _domain,
    _faces_and_volume,
)
from devtools.benchlab.well_collar import build_network
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import contains, volume
from devtools.reference_validator.verify.polytope import _canonical
from topomt import pyunitwizard as puw
from topomt.dfnd.core._homogeneous import cartesian
from topomt.dfnd.core.probe_regions import ProbeAtlas, cross, dot, height, sub
from topomt.dfnd.core.region_contacts import _partition_contacts

SHAPE = ROOT / 'parent_shape_observations_v1.json.gz'


def _atlas(model):
    return ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )


def _vertices(raw):
    return tuple(sorted({cartesian(p) for ring in raw for p in ring}))


def _candidates(atlas, box):
    # Power is convex. The smallest corner maximum is an upper bound on the
    # minimum power everywhere in the box. Keep equality for tied contact sites.
    corners = [tuple(x * atlas.scale for x in p) for p in box.vertices]
    upper = min(max(atlas.power(p, i) for p in corners) for i in atlas.sites)
    lower, higher = (tuple(x * atlas.scale for x in p) for p in (box.lower, box.upper))
    return [
        i
        for i in atlas.sites
        if sum(
            max(a - x, x - b, 0) ** 2
            for a, x, b in zip(lower, atlas.xyz[i], higher, strict=True)
        )
        - atlas.weights[i]
        <= upper
    ]


def _scaled_facets(faces, scale):
    for face in faces:
        cycle = [tuple(x * scale for x in p) for p in face]
        a, b, c = cycle[:3]
        normal = cross(sub(b, a), sub(c, a))
        yield (normal, dot(normal, a)), cycle


def _partition(model, atlas, box):
    if len(atlas.sites) != len(model.atoms) or not all(
        contains(model.domain, p) for p in box.vertices
    ):
        raise ValueError('This control needs distinct sites and a box inside the hull')
    hull = _domain(model, atlas.scale, box)
    candidates = _candidates(atlas, box)
    cells = []
    total = F(0)
    for i in candidates:
        cuts = [atlas.bisector(i, j) for j in candidates if i != j]
        raw = _clip(hull, cuts)
        faces, measure = _faces_and_volume(raw, atlas.scale)
        if not measure:
            continue
        vertices = _vertices(raw)
        if any(height(plane, p) > 0 for plane in cuts for p in vertices):
            raise ArithmeticError('The clipped cells violate exact power ownership')
        facets = list(_scaled_facets(faces, atlas.scale))
        cells.append((i, raw, vertices, facets))
        total += measure
    # Distinct owner powers can agree on a plane only, so equal volume proves
    # coverage with disjoint interiors. Retain lower-dimensional ties separately.
    if total != volume(box):
        raise ArithmeticError('The power partition does not cover the whole box')
    return hull, cells, candidates


def _power(p, atom, probe):
    return (
        sum((a - b) ** 2 for a, b in zip(p, atom.center, strict=True))
        - (atom.radius + probe) ** 2
    )


def _check_witness(model, box, atom, owner, record):
    """Check rational evidence against every obstacle, including pruned sites."""
    approach = point(list(map(F, record['approach_nm'])))
    approach_power = _power(approach, owner, model.probe)
    if (
        not contains(box, approach)
        or approach_power <= 0
        or any(_power(approach, a, model.probe) < approach_power for a in model.atoms)
    ):
        raise ArithmeticError('A contact has no strictly accessible approach witness')
    if 'limit_nm' in record:
        limit = point(list(map(F, record['limit_nm'])))
        powers = [(a, _power(limit, a, model.probe)) for a in model.atoms]
        if (
            not contains(box, limit)
            or _power(limit, atom, model.probe) != 0
            or any(
                power < 0
                or (power == 0 and dot(sub(approach, limit), sub(limit, a.center)) < 0)
                for a, power in powers
            )
        ):
            raise ArithmeticError('An isolated limit fails the all-atom geometry check')
        return

    free, blocked = [point(list(map(F, p))) for p in record['chord_nm']]
    if (
        not all(contains(box, p) for p in (free, blocked))
        or _power(blocked, atom, model.probe) >= 0
        or any(
            _power(free, a, model.probe) <= 0
            or _power(blocked, a, model.probe) < _power(blocked, atom, model.probe)
            for a in model.atoms
        )
    ):
        raise ArithmeticError('A contact chord fails the all-atom geometry check')


def _contacts_by_owner(model, atlas, box, cells, candidates, owner_at):
    parts = []
    walls: dict[int, dict] = defaultdict(dict)
    for i, raw, vertices, facets in cells:
        labels = {p: owner_at(p, i) for p in vertices if atlas.power(p, i) > 0}
        if not labels:
            continue
        atom = model.atoms[i]
        planes = [_canonical((*n, offset / atlas.scale)) for (n, offset), _ in facets]
        section = _section(
            tuple(point([x / atlas.scale for x in p]) for p in vertices),
            planes,
            atom.center,
            (atom.radius + model.probe) ** 2,
        )
        for region in set(labels.values()):
            if section['kind'] == 'patch':
                walls[region][i] = None
            else:
                walls.setdefault(region, {})
        parts.append((i, vertices, facets, labels, raw))

    def coordinates(p):
        return [str(F(x, atlas.scale)) for x in p]

    contacts = {}
    for region, hits in _partition_contacts(
        atlas, parts, walls, walls, candidates
    ).items():
        contacts[region] = records = {}
        for i, (dimension, owner, approach, start, stop) in hits.items():
            atom = model.atoms[i]
            record = {'dimension': dimension}
            if stop is None:
                record['limit_nm'] = coordinates(start)
            else:
                record['chord_nm'] = [coordinates(start), coordinates(stop)]
            record['approach_nm'] = coordinates(approach)
            record['power_owner_atom_index'] = model.atoms[owner].source_id
            _check_witness(model, box, atom, model.atoms[owner], record)
            records[atom.source_id] = record
    return contacts


def _measure_contacts(model, atlas, box, cells, candidates):
    return _contacts_by_owner(model, atlas, box, cells, candidates, lambda p, i: 0).get(
        0, {}
    )


def measure_contacts(model: Model, box: Box) -> dict[int, dict]:
    """List the contact dimensions and rational witnesses in a closed box."""
    atlas = _atlas(model)
    _, cells, candidates = _partition(model, atlas, box)
    return _measure_contacts(model, atlas, box, cells, candidates)


def _carriers(data, graph, component, atlas, box, hull, cells):
    limits = list(zip(box.lower, box.upper, strict=True))
    limits = [(lo * atlas.scale, hi * atlas.scale) for lo, hi in limits]
    active = set(component['tetrahedron_ids'])
    selected = set(component['region_ids'])
    free_cells = [
        (site, raw, _box(raw))
        for site, raw, vertices, _ in cells
        if any(atlas.power(p, site) > 0 for p in vertices)
    ]
    total = F(0)
    carriers = []
    for tid, raw_ids in enumerate(data.network.tetra_atoms):
        ids = tuple(map(int, raw_ids))
        corners = tuple(atlas.xyz[i] for i in ids)
        axes = [(min(axis), max(axis)) for axis in zip(*corners, strict=True)]
        if not _can_overlap(axes, limits):
            continue
        planes = list(atlas.planes(ids).values())
        if not planes:
            continue
        _, geometric = _faces_and_volume(_clip(hull, planes), atlas.scale)
        if not geometric:
            continue
        total += geometric
        for site, raw, bounds in free_cells:
            if not _can_overlap(axes, bounds):
                continue
            clipped = _clip(raw, planes)
            if not any(atlas.power(p, site) > 0 for p in _vertices(clipped)):
                continue
            if not _faces_and_volume(clipped, atlas.scale)[1]:
                continue
            if (
                tid not in active
                or not set(graph['cells'][tid]['region_ids']) <= selected
            ):
                raise ArithmeticError(
                    'A free box piece lies outside the captured parent'
                )
            atoms = sorted(int(data.network.atom_indices_map[i]) for i in ids)
            if atoms != graph['cells'][tid]['atom_indices']:
                raise ArithmeticError('The carrier lost its original source atoms')
            carriers.append(dict(tetrahedron_id=tid, atom_indices=atoms))
            break
    if total != volume(box) or not carriers:
        raise ArithmeticError('The Delaunay carriers do not cover the study box')
    return carriers


def _identity(topo, parent_id, model):
    support = _reference(topo, parent_id, 'probe_center_region')
    context = topo.input_context
    order = [a.source_id for a in model.atoms]
    if (
        context is None
        or context.source_id != support.context.source_id
        or (list(map(int, context.atom_indices)) != order)
    ):
        raise ArithmeticError(
            'The parent and input selection do not share a source map'
        )
    _check_model(topo.dfnd, model)
    return asdict(support)


def _bind(topo, parent_id, support, model, box, payload):
    if _identity(topo, parent_id, model) != support:
        raise ValueError('The box evidence belongs to a different captured parent')
    graph = topo.dfnd.dfn.region_graph
    for carrier in payload['carriers']:
        if (
            carrier['atom_indices']
            != graph['cells'][carrier['tetrahedron_id']]['atom_indices']
        ):
            raise ArithmeticError('The restored carrier has different source atoms')
    by_id = {a.source_id: a for a in model.atoms}
    for i, record in payload['contacts'].items():
        _check_witness(
            model, box, by_id[i], by_id[record['power_owner_atom_index']], record
        )


def _window(row):
    if row['case'] == 'stepped_floor':
        (run,) = [x for x in row['observations'] if x['shape'] == 'cleft_candidate']
        route = run['location']['route']
        path = [point(list(map(F, p))) for p in row['routes'][route]['route_nm']]
        box = Box((F(7, 16), -F(1, 2), F(1, 2)), (F(13, 16), F(1, 2), F(25, 16)))
        if (
            not path[0][0] < box.lower[0] < box.upper[0] < path[-1][0]
            or len({p[1:] for p in path}) != 1
        ):
            raise ValueError('The box has lost the admitted straight span')
        anchor = [(x, *path[0][1:]) for x in (box.lower[0], box.upper[0])]
    else:
        (station,) = row['observations']
        route = 'detour'
        detour = [point(list(map(F, p))) for p in row['routes'][route]['route_nm']]
        if station['location']['point_nm'] != row['routes'][route]['route_nm'][0]:
            raise ValueError('The detour starts at a different station')
        box = Box((-F(15, 16), -F(3, 8), F(1, 16)), (-F(11, 16), F(1, 4), F(9, 16)))
        anchor = detour
    if not contains(box, anchor[0]):
        raise ValueError('The checked path misses the study box')
    return box, route, anchor


def _capture(model, row, box, anchor, *, reordered):
    topo, data, graph, component, _ = _receive(build_network(model), model)
    (parent,) = [f.feature_id for f in topo.values() if f.feature_type == 'pocket']
    support = _identity(topo, parent, model)
    frozen = {
        **support,
        'context': {k: v for k, v in support['context'].items() if k != 'source_id'},
    }
    if not reordered and frozen != row['parent_support']:
        raise ValueError('The original query differs from the archived shape capture')
    route = topo.get_feature_route_clearance(parent, puw.quantity(anchor, 'nm'))
    exits = [[], [row['opening']]] if row['case'] == 'covered_groove' else [[], []]
    if route['status'] != 'measured' or route['endpoint_opening_ids'] != exits:
        raise ArithmeticError('The recorded path lost its original finite support')
    atlas = _atlas(model)
    hull, cells, candidates = _partition(model, atlas, box)
    carriers = _carriers(data, graph, component, atlas, box, hull, cells)
    contacts = _measure_contacts(model, atlas, box, cells, candidates)
    payload = dict(
        carriers=carriers,
        support_atom_indices=sorted(
            {i for cell in carriers for i in cell['atom_indices']}
        ),
        wall_atom_indices=sorted(
            i for i, witness in contacts.items() if witness['dimension'] == 2
        ),
        contactable_atom_indices=sorted(contacts),
        contacts=dict(sorted(contacts.items())),
    )
    (restored, saved_id, saved_support, saved_box, saved_payload) = _restore(
        (topo, parent, support, box, payload)
    )
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        _bind(restored, saved_id, saved_support, model, saved_box, saved_payload)
    if (
        saved_box != box
        or saved_payload != payload
        or restored.to_records() != topo.to_records()
    ):
        raise ArithmeticError('Saved readback changed the localized result')
    return dict(
        parent_support=frozen, pm_roundtrip=True, model_sha256=model.digest, **payload
    )


def study(case: str) -> dict:
    """Trace the local physical and structural roles across two source orders."""
    (row,) = [r for r in _read(SHAPE)['cases'] if r['case'] == case]
    model = (
        controls.fixture(case)[0]
        if case == 'stepped_floor'
        else replace(roof.fixture()[1], probe=F(0.14))
    )
    box, route, anchor = _window(row)
    original = _capture(model, row, box, anchor, reordered=False)
    reordered = _capture(
        replace(model, atoms=model.atoms[::-1]), row, box, anchor, reordered=True
    )
    before, after = (
        {i: hit['dimension'] for i, hit in record['contacts'].items()}
        for record in (original, reordered)
    )
    if before != after:
        raise ArithmeticError('The physical role changed with source order')
    return dict(
        schema='topomt.benchlab.local-atom-roles/1',
        case=case,
        shape_receipt_sha256=sha256(SHAPE.read_bytes()).hexdigest(),
        box_nm=[list(map(str, box.lower)), list(map(str, box.upper))],
        route=route,
        anchor_nm=[list(map(str, p)) for p in anchor],
        original=original,
        reversed_source_order=reordered,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=('stepped_floor', 'covered_groove'))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study(args.case))
