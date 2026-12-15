"""Transfer the opening and mesh-cut experiments to the two helical controls."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from time import process_time

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import corridor_path as route
from devtools.benchlab import helical_paths as paths
from devtools.benchlab import interior_bound as cut
from devtools.benchlab import opening_points as search
from devtools.benchlab.catalog_reference import HullLimits, catalog_hull_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.shape_study import locate
from devtools.reference_validator.model import Model, decode_point, point
from devtools.reference_validator.verify.geometry import _squared
from topomt._ackredit import attributed

NAME = 'helical_tube'
CASE = catalog.STUDIES / NAME
PROTOCOL = '9ec7bd609476f195267b2043f487928ddbe5f0ee9d95d3f2c94634cadfbf37cd'
REFERENCE = 'bd0417115ec031f4e6e1797c6ee5474fd0d44a1655d5c8878eaf404735ba1ec9'
CHECKED = 'lower_end_hull to upper_end_hull'


def receipt() -> dict:
    """Verify the predeclared protocol, independent receipt and original PDB."""
    for path, digest in (
        ('corridor_protocol.md', PROTOCOL),
        ('reference_v1.json', REFERENCE),
    ):
        if sha256((CASE / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Changed {path}')
    return catalog.read_reference(NAME)


def model_for(source: dict, profile: dict) -> Model:
    """Reconstruct the full center hull using the explicit triangular budget."""
    limits = HullLimits(max_centers=384, max_triangular_facets=244)
    return catalog_hull_model(catalog.PDBS[NAME], source, profile, hull_limits=limits)


def compare(result: dict, upper: F) -> str:
    """Compare squared distances exactly, without rounding a possible gap."""
    if not result['trials']:
        return 'no_path'
    best = F(result['trials']['widest']['metrics']['d2_nm2'])
    if best > upper:
        raise ArithmeticError('Physical lower witness exceeds a universal bound')
    return 'attained' if best == upper else 'gap'


def _upper(sites, cells, points, mouths):
    faces = cut.cover(sites.model.domain, points, cells)
    left, right = cut._terminals_from_record(mouths)
    side = cut._cut(points, faces, left, right)
    separating = cut.separator(faces, left, right, side)
    scores = []
    for face in separating:
        tri = [points[i] for i in face]
        scores.append(search._partition_maxima(tri, set(tri))[0])
    largest = max(scores)
    bound = min(largest, *(F(m['upper']['d2_nm2']) for m in mouths))
    return faces, dict(
        side=sorted(side),
        faces=[list(f) for f in separating],
        critical=[
            list(f) for f, s in zip(separating, scores, strict=True) if s == largest
        ],
        cut=search._bound(sites.radius, largest),
        upper=search._bound(sites.radius, bound),
    )


def _centers(sites, data, cells):
    atlas = route._probe_atlas(data.network, data.dfn.query.probe_radius, 'python')
    result = {}
    for i, cell in enumerate(cells):
        num, den = atlas._center_numerators(cell)
        p = point([F(x, den * atlas.scale) for x in num])
        if _squared(
            p, sites.model.atoms[cell[0]].center
        ) <= sites.floor or not sites.inside(p):
            continue
        scaled = tuple(F(x, den) for x in num)
        if not any(True for _ in atlas._lower_power_sites(scaled, cell[0])):
            result[i] = p
    return result


def _support(data, ends, mouths):
    for p, m in zip(ends, mouths, strict=True):
        pos = locate(data, p)
        if (
            pos['component_id'] != m['component']
            or route._opening(data.dfn.region_graph, pos) != m['opening']
        ):
            raise ArithmeticError('Endpoint support differs from the selected channel')


def _reference(profile, sites, ends):
    result = {}
    for name in ('end_chord', 'helical_route', CHECKED):
        supplied = profile['checked_paths'][name]
        path = list(map(decode_point, supplied['points_nm']))
        row = sites.measure(path)
        if (
            row['segments_clear'] != supplied['segments_clear']
            or [path[0], path[-1]] != ends
        ):
            raise ArithmeticError('Reference segment checks or endpoints changed')
        result[name] = row
    return result


def _summary(name, result):
    print(
        name,
        [
            (
                k,
                len(t['metrics']['points_nm']) - 1,
                round(float(F(t['metrics']['length_nm'][0])) * 10, 5),
                round(float(F(t['metrics']['capacity_nm'][0])) * 10, 6),
                t['metrics']['projection']['turns'],
            )
            for k, t in result['trials'].items()
        ],
        round(process_time(), 2),
        flush=True,
    )


@attributed('dfnd', route='benchlab')
def replay(index: int) -> dict:
    """Run a bounded helical profile, keeping supplied paths out of selection."""
    source = receipt()
    profile = source['profiles'][index]
    model = model_for(source, profile)
    sites = paths.Sites(model)
    topo = catalog.run(NAME, profile['probe_angstroms'], backend='python')
    data = getattr(topo, 'dfnd')
    counts = catalog.inspect(topo, source, profile)
    mouths = search.openings(model, data)
    choices = sorted(
        (min(search.position(p) for p in m['candidates'] if p['attains']), m)
        for m in mouths
        if m['attained']
    )
    choices.sort(key=lambda row: row[0][2])
    if len(choices) != 2:
        raise ValueError('Missing attaining point on a terminal support')
    ends = [p for p, m in choices]
    mouths = [m for p, m in choices]
    _support(data, ends, mouths)
    points = [a.center for a in model.atoms]
    if [a.source_id for a in model.atoms] != list(range(len(points))) or list(
        data.network.atom_indices_map
    ) != list(range(len(points))):
        raise ValueError('Unexpected atom order')
    cells = [sorted(map(int, t)) for t in data.network.tetra_atoms]
    print('mouths', counts, round(process_time(), 2), flush=True)
    faces, bound = _upper(sites, cells, points, mouths)
    upper = F(bound['upper']['d2_nm2'])
    print(
        'cut',
        len(bound['faces']),
        float(F(bound['upper']['limit_nm'][0])) * 10,
        round(process_time(), 2),
        flush=True,
    )
    vertices = _centers(sites, data, cells)
    print('empty centers', len(vertices), round(process_time(), 2), flush=True)
    auto = paths.proposals(sites, vertices, faces, ends)
    auto['status'] = compare(auto, upper)
    _summary('automatic', auto)
    fixed_ends = list(
        map(decode_point, profile['checked_paths']['end_chord']['points_nm'])
    )
    _support(data, fixed_ends, mouths)
    fixed = paths.proposals(sites, vertices, faces, fixed_ends)
    fixed_upper = min(upper, *(min(_squared(p, c) for c in points) for p in fixed_ends))
    fixed['upper'] = search._bound(sites.radius, fixed_upper)
    fixed['status'] = compare(fixed, fixed_upper)
    _summary('fixed', fixed)
    ref = _reference(profile, sites, fixed_ends)
    return dict(
        schema='topomt.benchlab.helical-corridor/1',
        protocol_sha256=PROTOCOL,
        reference_sha256=REFERENCE,
        model_sha256=model.digest,
        key=data.dfn.parameters['result_key'],
        probe_nm=str(model.probe),
        length_unit='nm',
        counts=counts,
        cells=cells,
        mouths=mouths,
        bound=bound,
        n_centers=len(vertices),
        automatic=auto,
        fixed=fixed,
        reference=ref,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('index', type=int, choices=(0, 1))
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, replay(args.index))
