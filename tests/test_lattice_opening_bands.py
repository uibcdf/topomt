"""Exercise both diagonals of every cyclic quadrilateral on the regular lattice."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations

from devtools.benchlab.crossing_area import _partition, _triangle
from devtools.benchlab.exposed_walls import LIMIT
from devtools.benchlab.lattice_exposure import REGULAR, _window, receive
from devtools.benchlab.local_exit_reference import model_for, receipt
from devtools.benchlab.local_exit_study import _opening_at
from devtools.benchlab.mesh_sections import _check_areas
from devtools.benchlab.opening_bands import SHIFTS, slices
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _interval
from devtools.reference_validator.model import decode_point, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.polytope import _evaluate
from tests.test_mesh_sections import _records
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.core.mesh_seams import _area
from topomt.dfnd.core.probe_regions import ProbeAtlas, _cap, dot, sub


def _empty_circles(sites):
    """Group coplanar integer sites by empty circles through noncollinear triples."""
    cells = set()
    for a, b, c in combinations(sites, 3):
        u, v = sub(b, a), sub(c, a)
        x, y, z = dot(u, u), dot(u, v), dot(v, v)
        det = x * z - y * y
        if not det:
            continue
        # Twice the circumcenter offset times the Gram determinant.
        t = tuple(z * (x - y) * p + x * (z - y) * q for p, q in zip(u, v, strict=True))
        boundary = []
        for site in sites:
            d = sub(site, a)
            sign = det * dot(d, d) - dot(d, t)
            if sign < 0:
                break
            if not sign:
                boundary.append(site)
        else:
            cells.add(tuple(boundary))
    return cells


def _tiles(model, atlas):
    for plane in domain_planes(model):
        sites = [
            atlas.xyz[i]
            for i, a in enumerate(model.atoms)
            if not _evaluate(plane, a.center)
        ]
        cells = _empty_circles(sites)
        omit = max(range(3), key=lambda j: abs(plane[j]))
        axes = tuple(j for j in range(3) if j != omit)
        polygons = [_cap(cell, plane[:3]) for cell in sorted(cells)]
        assert set().union(*polygons) == set(sites)
        assert sum(_area(p, axes) for p in polygons) == _area(
            _cap(sites, plane[:3]), axes
        )
        for ordered in polygons:
            if len(ordered) == 3:
                yield ((ordered,),)
            else:
                a, b, c, d = ordered
                yield (((a, b, c), (c, d, a)), ((b, c, d), (d, a, b)))


def _pieces(model, atlas, triangle):
    support, pieces = _partition(atlas, triangle)
    (witness,) = support.pieces
    parts = []
    for key, vertices, i in pieces:
        assert key == witness
        atom = model.atoms[i]
        corners = tuple(point([F(q, atlas.scale) for q in p]) for p in vertices)
        parts.append((corners, atom.center, (atom.radius + model.probe) ** 2))
    return [F(v, atlas.scale) for v in witness], parts


def _measure(model, data, atlas, triangle):
    x, parts = _pieces(model, atlas, triangle)
    hit = locate_anchor(data, puw.quantity(x, 'nm'), backend='python')
    assert hit['anchor_nm'] == list(map(str, x))
    total = _sum(_triangle(*part) for part in parts)
    assert total.lower > 0
    bands = {}
    for shift in SHIFTS:
        row = slices(parts, 0, shift)
        assert agree(_sum(row.values()), total)
        bands.update({(shift, i): a for i, a in row.items()})
    return _opening_at(hit), bands


def test_lattice_tips_have_the_exact_area_ratio_on_both_upper_faces():
    model = model_for(REGULAR, 0.4)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    cut = F(-9, 20)
    for ids, site, axes in [((19, 38, 47), 9, (0, 1)), ((23, 42, 51), 21, (0, 2))]:
        _, parts = _pieces(model, atlas, tuple(atlas.xyz[i] for i in ids))
        tips = []
        for tri, center, weight in parts:
            if center != model.atoms[site].center:
                continue
            # One vertex left of the cut. The x gap alone excludes the ball.
            x, y, z = sorted(p[0] for p in tri)
            assert center[0] < x < cut < y <= z and (x - center[0]) ** 2 > weight
            exact = F(_area(tri, axes), 2) * (cut - x) ** 2 / ((y - x) * (z - x))
            actual = slices([(tri, center, weight)], 0, F())[-2]
            assert 0 < actual.lower <= exact <= actual.upper
            tips.append(exact)
        assert len(tips) == 2 and min(tips) < F(1, 10**49)


def _tile_bounds(model, data, atlas, tilings):
    owners = set()
    results = []
    zero = _exact(0)
    for tiling in tilings:
        totals: dict[tuple, _Interval] = {}
        for triangle in tiling:
            owner, bands = _measure(model, data, atlas, triangle)
            owners.add(owner)
            for key, area in bands.items():
                totals[key] = totals.get(key, zero) + area
        results.append(totals)
    (owner,) = owners
    for key in set().union(*results):
        values = [row.get(key, zero) for row in results]
        # The sum of intersections is contained in every tiled sum.
        common = _Interval(max(v.lower for v in values), min(v.upper for v in values))
        yield owner, key, common, max(v.upper - v.lower for v in values)


def test_every_planar_subdivision_preserves_the_49_opening_profiles():
    model, data, source = receive(REGULAR, 0.4, 'python')
    (saved,) = (r for r in _records() if r['case'] == REGULAR)
    assert model.digest == saved['model_sha256']
    (profile,) = (
        p for p in receipt(REGULAR)['profiles'] if p['probe_angstroms'] == 0.4
    )
    indices = {
        source['openings'][_window(decode_point(p))]['id']: str(j)
        for j, p in enumerate(profile['opening_points_nm'])
    }
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    tiles = list(_tiles(model, atlas))
    assert Counter(map(len, tiles)) == {1: 4, 2: 57}
    totals: dict[str, dict[str, dict[int, _Interval]]] = defaultdict(
        lambda: defaultdict(dict)
    )
    widths: dict[tuple, F] = defaultdict(F)
    for tilings in tiles:
        for owner, (shift, i), area, width in _tile_bounds(model, data, atlas, tilings):
            bands = totals[indices[owner]]['x shifted' if shift else 'x']
            bands[i] = bands.get(i, _exact(0)) + area
            widths[owner, shift, i] += width
    expected = {
        j: {
            g: {int(i): _interval(v) for i, v in bands.items()}
            for g, bands in grids.items()
        }
        for j, grids in saved['meshes']['baseline']['openings'].items()
    }
    assert len(totals) == len(expected) == 49
    assert max(widths.values()) <= LIMIT
    _check_areas(expected, totals)
