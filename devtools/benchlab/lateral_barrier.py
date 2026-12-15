"""Bound lateral escape and test detours on fixed BenchLab passages."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations

from devtools.benchlab.local_exit_reference import (
    PROTOCOL,
    TUBE,
    _wall_cover,
    nm,
    station_positions,
    tube_path,
    vertical_exit,
)
from devtools.benchlab.wall_rays import _dot, along, check_event, first_event
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.boundary_volume import children
from devtools.reference_validator.verify.geometry import (
    _squared,
    cell_is_free,
    contains,
    segment_is_free,
)
from topomt._ackredit import attributed

HALF = nm(2)
END = nm(5.5)


def _blockers(model, a, b):
    """Return every source atom excluding any point on the closed segment."""
    if not all(contains(model.domain, p) for p in (a, b)):
        raise ValueError('Chord endpoint outside the hull')
    direction = tuple(y - x for x, y in zip(a, b, strict=True))
    norm2 = _squared(a, b)
    hits = []
    for atom in model.atoms:
        offset = tuple(x - y for x, y in zip(atom.center, a, strict=True))
        t = max(F(0), min(F(1), _dot(offset, direction) / norm2)) if norm2 else F()
        if (
            _squared(along(a, direction, t), atom.center)
            <= (atom.radius + model.probe) ** 2
        ):
            hits.append(atom.source_id)
    if bool(hits) == segment_is_free(model, a, b):
        raise ArithmeticError('Blockers disagree with the segment certificate')
    return sorted(hits)


def _cover_triangle(model, triangle, allowed, depth):
    """Return a complete subdivision, a free sample, or an unresolved cut."""
    atoms = [a for a in model.atoms if a.source_id in allowed]

    @cache
    def owners(p):
        return {
            a.source_id
            for a in atoms
            if _squared(p, a.center) <= (a.radius + model.probe) ** 2
        }

    pieces = []
    pending = [(triangle, '')]
    unresolved = False
    while pending:
        tri, code = pending.pop()
        for p in tri:
            if not owners(p):
                return dict(state='gap', point_nm=list(map(str, p)))
        common = set.intersection(*(owners(p) for p in tri))
        if common:
            pieces.append([code, min(common)])
        elif len(code) == depth:
            unresolved = True
        else:
            pending.extend(
                (child, code + str(i)) for i, child in enumerate(children(tri))
            )
    if unresolved:
        return dict(state='unresolved')
    return dict(state='covered', pieces=sorted(pieces))


def _sides(model, path, dry_atoms):
    if any(max(abs(p[0]), abs(p[1])) >= HALF for p in path):
        raise ValueError('Tube path outside the lateral test')
    if not path[0][2] < -END < END < path[-1][2]:
        raise ValueError('Tube path misses a cut')
    sides = {}
    atoms = {a.source_id for a in model.atoms}
    for i in (0, 1):
        for sign in (-1, 1):
            corners = []
            for u, z in [(-HALF, -END), (HALF, -END), (HALF, END), (-HALF, END)]:
                p = point((HALF * sign, u, z) if i == 0 else (u, HALF * sign, z))
                if any(_dot(h[:3], p) >= h[3] for h in domain_planes(model)):
                    raise ValueError('A square corner reaches or leaves the hull')
                corners.append(p)
            a, b, c, d = corners
            triangles = [(a, b, c), (a, c, d)]
            name = ('+' if sign > 0 else '-') + 'xy'[i]
            sides[name] = {
                key: [_cover_triangle(model, t, ids, 8) for t in triangles]
                for key, ids in [('all', atoms), ('dry_sources', dry_atoms)]
            }
    # This separate certificate rules out a route around the prism within the band.
    wall = _wall_cover(model)
    return dict(sides=sides, hull_facets=wall['facets'])


def _strip(model, stations):
    top = max(a.center[2] for a in model.atoms)
    z = stations[0][2]
    if not all(p[1] == 0 and p[2] == z for p in stations):
        raise ValueError('Unexpected groove baseline')
    if not all(vertical_exit(model, p) for p in stations):
        raise ValueError('A station lost its local exit')
    if not any(
        a == b == 0 and c > 0 and c * top == d for a, b, c, d in domain_planes(model)
    ):
        raise ValueError('Expected a horizontal upper hull facet')
    for k in range(4):
        w = HALF / 2**k
        box = Box(point((-END, -w, z)), point((END, w, top)))
        if all(contains(model.domain, p) for p in box.vertices) and cell_is_free(
            model, box
        ):
            return dict(half_width_nm=str(w), bottom_nm=str(z), top_nm=str(top))
    return dict(half_width_nm=None)


def _rays(model, p, tube):
    limit = nm(PROTOCOL['wall_range'])
    bits = PROTOCOL['distance_bits_nm']
    result = []
    for a, b in PROTOCOL['transverse_directions_fifths']:
        u, v = F(a, 5), F(b, 5)
        direction = point((u, v, 0) if tube else (0, u, v))
        event = first_event(model, p, direction, limit, bits=bits)
        check_event(model, p, direction, event, limit=limit, bits=bits)
        result.append(event)
    return result


@attributed('geometry', route='benchlab', retain=False)
def _passage(model, case, dry_atoms):
    tube = case == TUBE
    route = tube_path(model) if tube else []
    stations = station_positions(case, route)
    if not tube:
        route = stations
    axis = 2 if tube else 0
    for a, b in zip(route, route[1:]):
        if a[axis] >= b[axis] or not segment_is_free(model, a, b):
            raise ValueError('Expected an ordered, continuous free route')
    result = dict(
        path_nm=[list(map(str, p)) for p in route],
        stations_nm=[list(map(str, p)) for p in stations],
        chords=[
            dict(start=i, end=j, blockers=_blockers(model, stations[i], stations[j]))
            for i, j in combinations(range(len(stations)), 2)
        ],
        rays=[_rays(model, p, tube) for p in stations],
    )
    if tube:
        result['axis_blockers'] = _blockers(
            model, point((0, 0, stations[0][2])), point((0, 0, stations[-1][2]))
        )
        result.update(_sides(model, route, dry_atoms))
    else:
        result['strip'] = _strip(model, stations)
    return result
