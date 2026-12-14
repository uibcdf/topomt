"""Bracket a uniform-sphere corridor by a mesh cut and a physical polyline."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from devtools.benchlab import centering_study as study
from devtools.benchlab import corridor_path as route
from devtools.benchlab import opening_points as search
from devtools.benchlab.endpoint_bound import _nonnegative
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import _determinant, point
from devtools.reference_validator.verify.geometry import _squared, contains, volume
from topomt._ackredit import attributed

PROTOCOL = 'e4e3e6fe3ffca3ac5e83b9baf213155e7b14278a401265b3f6aa10c76a6c57ea'
PARENT = '415a5870053284c07b0547820ac1c98332562283d6506d03929a5b9f9122d40b'


def corner_bound(triangle: list) -> F:
    """Bound squared distance to the nearest corner by the enclosing ball."""
    a, b, c = sorted(_squared(x, y) for x, y in combinations(triangle, 2))
    if c >= a + b:
        return c / 4
    return a * b * c / (4 * a * b - (a + b - c) ** 2)


def _side(a, b, c, d):
    return _determinant(
        *(tuple(x - y for x, y in zip(p, a, strict=True)) for p in (b, c, d))
    )


def cover(domain, points: list, cells: list) -> dict:
    """Require a one-layer cover with opposite internal sides and hull boundary."""
    if not all(contains(domain, p) for p in points):
        raise ValueError('Vertex outside the declared hull')
    faces = defaultdict(list)
    total = F(0)
    for i, cell in enumerate(cells):
        if (
            len(set(cell)) != 4
            or len(cell) != 4
            or not 0 <= min(cell) <= max(cell) < len(points)
        ):
            raise ValueError('Invalid tetrahedron')
        a, b, c, d = sorted(cell)
        det = _side(points[a], points[b], points[c], points[d])
        if not det:
            raise ValueError('Flat tetrahedron')
        total += abs(det)
        for j, face in enumerate(combinations((a, b, c, d), 3)):
            faces[face].append((i, (det > 0) != bool(j % 2)))
    if total != volume(domain) * 6:
        raise ValueError('Inconsistent hull volume')
    for face, pair in faces.items():
        if len(pair) == 1:
            a, b, c = (points[i] for i in face)
            if any(
                (_side(a, b, c, d) < 0 if pair[0][1] else _side(a, b, c, d) > 0)
                for d in points
            ):
                raise ValueError('Unpaired interior face')
        elif len(pair) != 2 or pair[0][1] == pair[1][1]:
            raise ValueError('Inconsistent neighbors')
    return {f: [i for i, _ in owners] for f, owners in faces.items()}


def _terminals(faces, terminal):
    if not terminal or any(len(faces.get(face, [])) != 1 for face in terminal):
        raise ValueError('Missing terminal support')
    return {faces[f][0] for f in terminal}


def separator(faces: dict, left: set, right: set, reachable: set) -> list:
    """Return every shared face between the two sides of a verified cut."""
    if not _terminals(faces, left) <= reachable or _terminals(faces, right) & reachable:
        raise ValueError('Terminal supports are not separated')
    return sorted(
        f for f, cell in faces.items() if len({i in reachable for i in cell}) == 2
    )


def _cut(points, faces, left, right):
    # Binary search on actual face bounds. Allow all travel inside each cell.
    links = defaultdict(list)
    weights = set()
    for face, pair in faces.items():
        if len(pair) == 2:
            a, b = pair
            w = corner_bound([points[i] for i in face])
            weights.add(w)
            links[a].append((b, w))
            links[b].append((a, w))
    levels = sorted(weights)
    start, end = _terminals(faces, left), _terminals(faces, right)

    def flood(level):
        seen = set(start)
        queue = list(seen)
        while queue:
            for j, w in links[queue.pop()]:
                if j not in seen and w > level:
                    seen.add(j)
                    queue.append(j)
        return seen

    lo, hi = -1, len(levels) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if flood(levels[mid]) & end:
            lo = mid
        else:
            hi = mid
    return flood(levels[hi])


def clears(points: list, a: tuple, b: tuple, threshold: F) -> bool:
    """Test a closed squared-distance threshold including segment interiors."""
    length = _squared(a, b)
    for p in points:
        try:
            _nonnegative(_squared(p, a) - threshold, _squared(p, b) - threshold, length)
        except ValueError:
            return False
    return True


def _vertices(data, points, cells, domain, threshold):
    atlas = route._probe_atlas(data.network, data.dfn.query.probe_radius, 'python')
    result = {}
    for i, cell in enumerate(cells):
        num, den = atlas._center_numerators(cell)
        p = point([F(x, den * atlas.scale) for x in num])
        d2 = _squared(points[cell[0]], p)
        if (
            d2 >= threshold
            and contains(domain, p)
            and all(_squared(q, p) >= d2 for q in points)
        ):
            result[i] = p
    return result


def _path(points, vertices, faces, ends, d2):
    links = defaultdict(list)
    for face, pair in faces.items():
        if len(pair) != 2 or not all(i in vertices for i in pair):
            continue
        a, b = pair
        # On the segment the three shared sites remain nearest by convexity
        # of their Voronoi cells. The winner is rechecked against all sites.
        if clears([points[face[0]]], vertices[a], vertices[b], d2):
            links[a].append(b)
            links[b].append(a)
    queue: deque[tuple[int, list[int]]] = deque([(-1, [])])
    reached = set()
    while queue:
        i, path = queue.popleft()
        p = ends[0] if i == -1 else vertices[i]
        if clears(points, p, ends[1], d2):
            return path
        for j in sorted(vertices if i == -1 else links[i]):
            if j not in reached and (i != -1 or clears(points, p, vertices[j], d2)):
                reached.add(j)
                queue.append((j, [*path, j]))
    return None


def _terminals_from_record(mouths):
    return [{tuple(sorted(f['atom_ids'])) for f in m['faces']} for m in mouths]


@attributed('dfnd', route='benchlab')
def replay() -> dict:
    """Compare the complete automatic mouth supports with an internal cut."""
    case = study.tube.CASE
    if (
        sha256((case / 'interior_bound_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Different protocol')
    original = study._read(case / 'opening_points_v1.json.gz', PARENT)['bend']
    model = study.bend_model()
    data = getattr(study.catalog.run(study.CASE, 1.4, backend='python'), 'dfnd')
    route._check_model(data, model)
    if (
        original['key'] != data.dfn.parameters['result_key']
        or model.digest != original['model_sha256']
    ):
        raise ValueError('Different model or graph')
    (radius,) = {a.radius for a in model.atoms}
    points = [a.center for a in model.atoms]
    if [a.source_id for a in model.atoms] != list(range(len(points))) or list(
        data.network.atom_indices_map
    ) != list(range(len(points))):
        raise ValueError('Expected original site order')
    cells = [sorted(map(int, t)) for t in data.network.tetra_atoms]
    faces = cover(model.domain, points, cells)
    left, right = _terminals_from_record(original['mouths'])
    side = _cut(points, faces, left, right)
    cut = separator(faces, left, right, side)
    # Recheck the cut by polygon clipping, independent of the search formula.
    scores = []
    for face in cut:
        tri = [points[i] for i in face]
        scores.append(search._partition_maxima(tri, set(tri))[0])
    d2 = max(scores)
    upper = search._bound(radius, d2)
    print(
        'cut',
        len(cut),
        len(cells),
        len(side),
        float(F(upper['limit_nm'][0])) * 10,
        flush=True,
    )
    result = dict(
        schema='topomt.benchlab.interior_bound/1',
        length_unit='nm',
        protocol_sha256=PROTOCOL,
        parent_sha256=PARENT,
        key=original['key'],
        model_sha256=model.digest,
        cells=cells,
        side=sorted(side),
        faces=[list(f) for f in cut],
        critical=[list(f) for f, s in zip(cut, scores, strict=True) if s == d2],
        upper=upper,
    )
    ends = study._path(original['metrics'])[::16]
    vertices = _vertices(data, points, cells, model.domain, d2)
    path = _path(points, vertices, faces, ends, d2)
    print('centers', len(vertices), 'path', path, flush=True)
    if path is None:
        return result
    coords = [ends[0], *[vertices[i] for i in path], ends[1]]
    metrics = route.measure(model, coords)
    if not metrics['clear'] or metrics['capacity_nm'] != upper['limit_nm']:
        raise ArithmeticError('New route does not reproduce the cut bound')
    if not all(clears(points, a, b, d2) for a, b in zip(coords, coords[1:])):
        raise ArithmeticError('Invalid lower witness')
    passage = study.parent._both_ways(model, data, coords)
    if any(passage[k] != original['passage'][k] for k in ('component', 'openings')):
        raise ArithmeticError('Wrong corridor')
    return dict(result, vertices=path, metrics=metrics, passage=passage)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    _write(parser.parse_args().output, replay())
