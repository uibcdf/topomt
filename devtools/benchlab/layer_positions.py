"""All-site clearance and separating sections for the layer and packing studies."""

from fractions import Fraction as F
from itertools import combinations, product

from devtools.benchlab.shell_reference import bracket
from devtools.reference_validator.model import Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)

PROBES = {
    'onion_shells_3': (1.4,),
    'pathological_star_void': (1.4,),
    'two_chambers_septum': (1.4,),
    'swiss_cheese_sparse': (1.4,),
    'packed_blob_dense': (1.4, 1.402),
    'pathological_packed_blob_loose': (1.4, 2.0),
}


def positions(case: str) -> tuple:
    """Return exact rational landmarks in nm, including the nominal cut centers."""
    origin = (0, 0, 0)
    blob = (origin, (-1, 3, 2))
    # The last five star samples approximate arm directions at 5 Å.
    rows = {
        'onion_shells_3': (origin, (9, 0, 0), (15, 0, 0), (-9, 0, 0), (-15, 0, 0)),
        'pathological_star_void': (
            origin,
            (1, 1, 0),
            (5, 0, 0),
            ('1.5', '4.8', 0),
            (-4, 3, 0),
            (-4, -3, 0),
            ('1.5', '-4.8', 0),
        ),
        'two_chambers_septum': ((-5, 0, 0), origin, (5, 0, 0)),
        'swiss_cheese_sparse': tuple(product((-7, 1, 9), repeat=3)),
        'packed_blob_dense': blob,
        'pathological_packed_blob_loose': blob,
    }[case]
    return tuple(point([F(x) / 10 for x in row]) for row in rows)


def landmarks(case: str, model: Model) -> list[dict]:
    """Compute exact fit independent of the hull, retaining tied nearest sites."""
    if len({a.radius for a in model.atoms}) != 1:
        raise ValueError('Clearance requires a uniform radius')
    radius = model.atoms[0].radius
    result = []
    for p in positions(case):
        d = {a.source_id: _squared(a.center, p) for a in model.atoms}
        q = min(d.values())
        result.append(
            dict(
                position_nm=list(map(str, p)),
                nearest_sites=sorted(i for i in d if d[i] == q),
                free_in_space=q > (radius + model.probe) ** 2,
                capacity_A=list(bracket(q, radius)),
            )
        )
    return result


def disk_squared(u: tuple, v: tuple, w: tuple) -> F:
    """Bound the squared distance from any triangle point to its nearest corner."""
    a, b, c = sorted((_squared(u, v), _squared(v, w), _squared(w, u)))
    # The minimal enclosing disk uses the longest side or all three corners.
    # For any convex combination, the weighted mean square distance to those
    # corners is at most the squared disk radius.
    return c / 4 if c >= a + b else a * b * c / (4 * a * b - (a + b - c) ** 2)


def check_cage(model: Model, ids: list[int], xyz: list[str]) -> list[F]:
    """Check a strict free point and all four walls of a tetrahedral enclosure."""
    sites = {a.source_id: a for a in model.atoms}
    if len(ids) != 4 or len(set(ids)) != 4:
        raise ValueError('Expected four sites')
    corners = tuple(sites[i].center for i in ids)
    v = point(list(map(F, xyz)))
    if not contains(Tetrahedron(corners), v) or not point_is_free(model, v):
        raise ValueError('Missing a free position in the proposed enclosure')
    bounds = [disk_squared(*face) for face in combinations(corners, 3)]
    if max(bounds) > min((sites[i].radius + model.probe) ** 2 for i in ids):
        raise ValueError('Insufficient evidence for complete face coverage')
    return bounds


def septum(model: Model) -> dict:
    """Cover a rectangle containing the entire x=0 section by 49 closed balls."""
    grid = tuple(F(3 * k, 10) for k in range(-3, 4))
    breaks = []
    for axis in (1, 2):
        values = [a.center[axis] for a in model.atoms]
        edges = [
            min(values),
            *((x + y) / 2 for x, y in zip(grid, grid[1:])),
            max(values),
        ]
        if any(x >= y for x, y in zip(edges, edges[1:])):
            raise ValueError('Invalid section bounds')
        breaks.append(edges)
    ids = []
    bound = F(0)
    for i, j in product(range(7), repeat=2):
        p = point((0, grid[i], grid[j]))
        site = min(model.atoms, key=lambda a: _squared(p, a.center))
        # A convex squared distance attains a maximum at a tile corner.
        corners = product(breaks[0][i : i + 2], breaks[1][j : j + 2])
        worst = max(_squared(point((0, y, z)), site.center) for y, z in corners)
        if worst > (site.radius + model.probe) ** 2:
            raise ValueError('The assigned site does not cover the tile')
        bound = max(bound, worst)
        ids.append(site.source_id)
    if len(set(ids)) != 49:
        raise ValueError('Expected an intact septum layer')
    return dict(indices=ids, cover_squared_nm2=str(bound))
