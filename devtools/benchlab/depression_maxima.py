"""Resolve residual clearance maxima with exact four-site certificates."""

from itertools import combinations
from math import comb

from devtools.benchlab.escape_cover import center_escape_cover
from devtools.benchlab.escape_maxima import encloses_witness
from devtools.benchlab.tetrahedron_connectivity import _power_center
from devtools.reference_validator.model import Model
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _cross, _dot


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def _inradius2(vectors):
    # Enumerate the supporting planes of the nearest sites in the frame
    # of a verified interior point. Coplanar facet repetitions are harmless.
    distances = []
    for a, b, c in combinations(vectors, 3):
        normal = _cross(_sub(b, a), _sub(c, a))
        if not any(normal):
            continue
        offset = _dot(a, normal)
        values = [_dot(v, normal) - offset for v in vectors]
        if max(values) <= 0 or min(values) >= 0:
            distances.append(offset**2 / _dot(normal, normal))
    return min(distances)


def _peak(model, p):
    distances = [_squared(a.center, p) for a in model.atoms]
    d2 = min(distances)
    near = [atom for atom, d in zip(model.atoms, distances, strict=True) if d == d2]
    if d2 <= (near[0].radius + model.probe) ** 2:
        return None
    vectors = [_sub(a.center, p) for a in near]
    if not encloses_witness(vectors):
        return None
    delta2 = _inradius2(vectors)
    if not 0 < delta2 <= d2:
        raise ArithmeticError('Invalid clearance maximum certificate')
    # For every unit u, one nearest site projects at least delta along u.
    # At p + delta*u this bounds squared nearest distance by d2 - delta2.
    return dict(
        point_nm=list(map(str, p)),
        sites=sorted(a.source_id for a in near),
        nearest2_nm2=str(d2),
        inradius2_nm2=str(delta2),
    )


def maxima(model: Model, *, budget: int = 25001, limit: int = 4096) -> dict:
    """Resolve possible interior maxima on the entire atomic-center hull.

    Only a full-dimensional nearest set can surround a maximum. Every
    surviving one therefore contains at least one independent quadruple
    in a residual box. Recheck each distinct candidate against every atom.
    """
    if len({a.center for a in model.atoms}) != len(model.atoms):
        raise ValueError('Duplicate centers require a separate source map')
    residual: set[tuple[int, ...]] = set()
    cover = center_escape_cover(model, budget=budget, residual=residual)
    work = sum(comb(len(group), 4) for group in residual)
    if work > limit:
        return dict(status='unresolved', cover=cover, quadruples=work, maxima=None)
    candidates = set()
    for group in residual:
        for ids in combinations(group, 4):
            atoms = tuple(model.atoms[i] for i in ids)
            a, b, c, d = (atom.center for atom in atoms)
            if not _dot(_sub(d, a), _cross(_sub(b, a), _sub(c, a))):
                continue
            p, power = _power_center(atoms, model.probe)
            if power > 0:
                candidates.add(p)
    peaks = [row for p in sorted(candidates) if (row := _peak(model, p)) is not None]
    return dict(
        status='witnessed' if peaks else 'no_trapping',
        cover=cover,
        quadruples=work,
        maxima=peaks,
    )
