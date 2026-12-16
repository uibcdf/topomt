"""Project a curved free boundary and compare it with sampled first exits."""

from fractions import Fraction as F
from functools import cache
from math import cos, pi, sin, sqrt

import numpy as np

from devtools.benchlab.crossing_area import _triangle
from devtools.benchlab.exposed_walls import _area, _plane
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume, _sum
from devtools.benchlab.route_escape import Station
from devtools.benchlab.wall_fraction import pooled
from devtools.reference_validator.model import Model
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _outward, _sqrt
from devtools.reference_validator.verify.geometry import volume
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import cross, dot, sub

AXES = dict(x=(1, 0, 0), y=(0, 1, 0), z=(0, 0, 1))


@attributed('geometry', route='benchlab', retain=False)
def projection(model: Model, prepared: tuple, direction: tuple[int, int, int]) -> dict:
    """Integrate absolute normal projections over one checked free component."""
    if (
        len(direction) != 3
        or not any(direction)
        or any(type(x) is not int for x in direction)
    ):
        raise ValueError('Expected a nonzero integer direction')
    scale, raw, cells = prepared
    planes = {_plane(p[:3], p[3]) for p in domain_planes(model)}
    length2 = dot(direction, direction)
    covered = F()
    wall = hull = balance = _exact(0)
    for atom in model.atoms:
        i = atom.source_id
        if not cells[i]['free_vertices']:
            covered += _faces_and_volume(raw[i], scale)[1]
            continue
        radius2 = (atom.radius + model.probe) ** 2
        for sign in (-1, 1):
            # Cut through the sphere center. On this half the free-space
            # normal on the sphere has the opposite sign to the displacement.
            n = tuple(-sign * x for x in direction)
            offset = dot(n, atom.center) * scale
            if offset.denominator != 1:
                raise ValueError('The cutting plane missed the integer site grid')
            piece = _clip(raw[i], [(n, offset.numerator)])
            faces, size = _faces_and_volume(piece, scale)
            covered += size
            flux = _exact(0)
            for face in faces:
                a, b, c = face[:3]
                normal = cross(sub(b, a), sub(c, a))
                cosine = dot(normal, direction)
                if not cosine:
                    continue
                free = _sum(
                    _triangle((a, face[j], face[j + 1]), atom.center, radius2)
                    for j in range(1, len(face) - 1)
                )
                if not free.upper:
                    continue
                weight = _exact(cosine) / _sqrt(dot(normal, normal) * length2, 256)
                term = _outward(free * weight, 192)
                flux += term
                if _plane(normal, dot(normal, a)) in planes:
                    hull += term if cosine > 0 else _exact(0) - term
                    balance += term
            # The flux of a constant vector through the closed half cell
            # vanishes. Planar faces include the cut, while H never does.
            wall += _area(flux * _exact(sign))
            balance -= flux
    if covered != volume(model.domain) or not balance.lower <= 0 <= balance.upper:
        raise ArithmeticError('Incomplete partition or nonzero signed flux')
    return pooled([dict(wall=_area(wall), hull=_area(hull))])


def angular_pattern(
    directions: list | np.ndarray, weights: list | np.ndarray | None = None
) -> tuple[float, float, float] | None:
    """Measure degrees 1, 2 and 4 conditional on observed direct exits.

    Give each vector its solid angle weight. Equal weights assume equal-area
    cells. With no observed exits the conditional law is undefined.
    """
    u = np.asarray(directions, dtype=float)
    if not len(u):
        return None
    if u.ndim != 2 or u.shape[1] != 3:
        raise ValueError('Expected three coordinates per direction')
    lengths = np.linalg.norm(u, axis=1)
    if not np.isfinite(lengths).all() or np.any(lengths <= 0):
        raise ValueError('Expected nonzero finite directions')
    u = u / lengths[:, None]
    w = np.ones(len(u)) if weights is None else np.asarray(weights, dtype=float)
    if w.shape != (len(u),) or np.any(w < 0) or not 0 < w.sum() < np.inf:
        raise ValueError('Expected finite nonnegative weights of positive total')
    w = w / w.sum()
    # Trace-free Cartesian moments avoid subtracting two nearly equal
    # scalars when the dipole or higher harmonics vanish by symmetry.
    eye = np.eye(3)
    second = np.einsum('n,ni,nj->ij', w, u, u)
    fourth = np.einsum('n,ni,nj,nk,nl->ijkl', w, u, u, u, u)
    for pairing in ('ij,kl', 'ik,jl', 'il,jk'):
        product = pairing + '->ijkl'
        fourth += np.einsum(product, eye, eye) / 35
        fourth -= np.einsum(product, eye, second) / 7
        fourth -= np.einsum(product, second, eye) / 7
    return (
        float(np.linalg.norm(w @ u)),
        float(sqrt(3 / 2) * np.linalg.norm(second - eye / 3)),
        float(sqrt(35 / 8) * np.linalg.norm(fourth)),
    )


@cache
def _directions(height):
    # Cylindrical equal-area cells, ordered north to south and west to east.
    for_grid = []
    for i in range(height):
        z = 1 - (2 * i + 1) / height
        r = sqrt(1 - z * z)
        row = []
        for j in range(2 * height):
            phi = pi * ((j + 0.5) / height - 1)
            row.append(tuple(round(x * 2**32) for x in (r * cos(phi), r * sin(phi), z)))
        for_grid.append(tuple(row))
    return tuple(for_grid)


@attributed('geometry', route='benchlab', retain=False)
def view(model: Model, p: tuple) -> dict:
    """Record direct exits on two sampled grids and six independent axis rays."""
    station = Station(model, p)
    axes = [
        ('+' if sign == 1 else '-') + key
        for key, d in AXES.items()
        for sign in (1, -1)
        if station.shoot(tuple(sign * x for x in d)) is not None
    ]

    def sample(height):
        return [
            ''.join('1' if station.shoot(d) is not None else '0' for d in row)
            for row in _directions(height)
        ]

    grid = sample(64)
    return dict(
        point_nm=list(map(str, p)),
        axes=axes,
        map=grid,
        exits=sum(r.count('1') for r in grid),
        coarse_exits=sum(r.count('1') for r in sample(32)),
    )
