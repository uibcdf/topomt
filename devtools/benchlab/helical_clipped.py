"""Test whole-hull routes on a complete clipped nearest-site skeleton."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import process_time

from devtools.benchlab import helical_paths as paths
from devtools.benchlab import helical_study as study
from devtools.benchlab import opening_points as search
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.centering_study import _path
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_profiles import _clipped_power_cells
from devtools.benchlab.probe_access_volumes import _domain
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Atom, Model, point
from devtools.reference_validator.power_contracts import bounding_planes
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import (
    _dot,
    _evaluate,
    _integer_coordinates,
    _vertices,
)
from devtools.reference_validator.verify.power_cells import (
    _geometric_edges,
    _planes,
    _power_forms,
)
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas

PROTOCOL = 'f057a19c56708c371d15d3749214da6a4944ebeba283dd602fc04a5f4f2c6995'
PARENTS = {
    '1_4': 'f2bc681f3b85c7b6cebca5e58ead28bc40e0f97228f13e82650b435a9150b5a4',
    '2_2': 'c37f44f2f9a7041212efc282689b2c52b72c70edca1a89425a5d743d90251136',
}


def check_cell(model: Model, atom: Atom, forms: dict, vertices: tuple) -> tuple:
    """Reconstruct a bounded intersection and test all omitted inequalities."""
    if not 4 <= len(vertices) <= 128:
        raise ValueError('Cell vertex budget or dimension')
    planes = _planes(model, atom, forms=forms)
    box = set(bounding_planes(model))
    scaled = [_integer_coordinates(v) for v in vertices]
    support = []
    for i, p in enumerate(planes):
        active = 0
        for v, d in scaled:
            h = _dot(p, v) - p[3] * d
            if h > 0:
                raise ValueError('Clipped vertex violates a source constraint')
            active += h == 0
        if p in box or active >= 3:
            support.append(i)
    kept = tuple(planes[i] for i in support)
    if not box.issubset(kept) or vertices != _vertices(kept, HullLimits(max_facets=48)):
        raise ValueError('Clipped cell vertex inventory differs')
    return support, _geometric_edges(scaled, kept)


def skeleton(sites: paths.Sites) -> tuple:
    """Merge coincident vertices and complete edges of all certified cells."""
    model = sites.model
    if not 1 <= len(model.atoms) <= 384 or len(set(sites.xyz)) != len(model.atoms):
        raise ValueError('Expected up to 384 distinct centers')
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    hull = _domain(model, atlas.scale, None)
    forms = _power_forms(model)
    index: dict[tuple, int] = {}
    edges: set[tuple[int, ...]] = set()
    supports = []
    for i, raw in _clipped_power_cells(atlas, hull):
        vertices = tuple(
            sorted(
                {
                    point([F(x, p[3] * atlas.scale) for x in p[:3]])
                    for ring in raw
                    for p in ring
                }
            )
        )
        support, pairs = check_cell(model, model.atoms[i], forms, vertices)
        supports.append(support)
        ids = [index.setdefault(p, len(index)) for p in vertices]
        edges.update(tuple(sorted((ids[a], ids[b]))) for a, b in pairs)
    if len(supports) != len(model.atoms):
        raise ArithmeticError('Incomplete nearest-site coverage')
    return list(index), sorted(edges), supports


def boundary_limit(
    sites: paths.Sites, points: list, edges: list, left: set, right: set
) -> dict:
    """Find a cut of the entire clipped skeleton, using both terminal faces."""
    if not left or not right or left & right:
        raise ValueError('Expected two disjoint nonempty sets of boundary vertices')
    network = paths.Network()
    for a, b in edges:
        d, _ = sites.limit(points[a], points[b])
        network.link(a, b, points[a], points[b], d)
    # Connect each terminal to every vertex of its supporting faces.
    # These arcs charge exactly the available squared radius at the vertex.
    for terminal, group in [(-1, left), (-2, right)]:
        for i in sorted(group):
            d = min(_squared(points[i], a.center) for a in sites.model.atoms)
            network.edges[terminal].append((i, d, 0, 0))
            network.edges[i].append((terminal, d, 0, 0))
    maximum = network._widest(-1, -2)
    if maximum is None or maximum <= sites.floor:
        raise ArithmeticError('Clipped graph does not support the known connection')
    reached = {-1}
    todo = [-1]
    while todo:
        for j, d, _, _ in network.edges[todo.pop()]:
            if j not in reached and d > maximum:
                reached.add(j)
                todo.append(j)
    if -2 in reached:
        raise ArithmeticError('Strict passage above the proposed limit')
    barrier = sorted(
        [i, j]
        for i in reached
        for j, d, _, _ in network.edges[i]
        if j not in reached and d == maximum
    )
    return dict(
        upper=search._bound(sites.radius, maximum),
        side=sorted(reached),
        critical=barrier,
    )


def _terminal(sites, points, mouth):
    contacts: set[int] = set()
    for face in mouth['faces']:
        tri = [sites.model.atoms[i].center for i in face['atom_ids']]
        (plane,) = [p for p in sites.planes if all(_evaluate(p, v) == 0 for v in tri)]
        contacts.update(i for i, x in enumerate(points) if _evaluate(plane, x) == 0)
    return contacts


def source(label: str) -> dict:
    """Authenticate the first transfer study before the clipped comparison."""
    return _read(study.CASE / f'corridor_{label}_v1.json.gz', PARENTS[label])


def _profile(sites, points, edges, prior):
    left, right = [_terminal(sites, points, m) for m in prior['mouths']]
    proof = boundary_limit(sites, points, edges, left, right)
    upper = F(proof['upper']['d2_nm2'])
    eligible = {
        i: p
        for i, p in enumerate(points)
        if all(_squared(p, a.center) > sites.floor for a in sites.model.atoms)
    }
    boundary = {
        i
        for i, p in eligible.items()
        if any(_evaluate(h, p) == 0 for h in sites.planes)
    }
    row = dict(
        bound=proof,
        eligible=len(eligible),
        boundary=sorted(boundary),
        terminals=[sorted(left), sorted(right)],
        key=prior['key'],
        model_sha256=sites.model.digest,
    )
    print(
        'upper',
        10 * float(F(proof['upper']['limit_nm'][0])),
        len(eligible),
        len(boundary),
        process_time(),
        flush=True,
    )
    for kind in ('automatic', 'fixed'):
        path = _path(prior[kind]['trials']['length']['metrics'])
        ends = [path[0], path[-1]]
        result = paths.proposals(sites, eligible, dict(enumerate(edges)), ends)
        result['status'] = study.compare(result, upper)
        for trial in result['trials'].values():
            trial['boundary_vertices'] = sorted(set(trial['vertices']) & boundary)
        row[kind] = result
        study._summary(kind, result)
    return row


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Recompute both profiles with identical nearest cells and distinct probes."""
    if (
        sha256((study.CASE / 'clipped_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Different protocol')
    receipt = study.receipt()
    results = {}
    base = study.model_for(receipt, receipt['profiles'][0])
    points, edges, supports = skeleton(paths.Sites(base))
    print('skeleton', len(points), len(edges), process_time(), flush=True)
    for label, profile in zip(PARENTS, receipt['profiles'], strict=True):
        model = study.model_for(receipt, profile)
        prior = source(label)
        if (
            model.digest != prior['model_sha256']
            or model.atoms != base.atoms
            or model.domain != base.domain
        ):
            raise ValueError('Different model or nearest-site geometry')
        results[label] = _profile(paths.Sites(model), points, edges, prior)
    return dict(
        schema='topomt.benchlab.helical-clipped/1',
        length_unit='nm',
        protocol_sha256=PROTOCOL,
        parents=PARENTS,
        n_vertices=len(points),
        n_edges=len(edges),
        supports=supports,
        profiles=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
