"""Check interior clearance maxima in an independently replayed power partition."""

from fractions import Fraction as F
from itertools import combinations

from devtools.reference_validator.model import Box, Model, decode_point
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _cross, _dot

Point = tuple[F, F, F]


def encloses_witness(vectors: list[Point]) -> bool:
    """Return whether the origin is interior to the convex hull of the vectors."""
    if len(vectors) < 4:
        return False
    for u, v in combinations(vectors, 2):
        normal = _cross(u, v)
        if any(normal):
            signs = [_dot(normal, w) for w in vectors]
            if min(signs) >= 0 or max(signs) <= 0:
                return False
    # When all pairs are parallel there was no nonzero cross product.
    origin = vectors[0]
    return any(any(_cross(origin, v)) for v in vectors[1:])


def interior_maxima(model: Model, proof: dict, digest: str) -> dict:
    """Enumerate strict interior clearance maxima above the current probe."""
    if not isinstance(model.domain, Box) or len({a.radius for a in model.atoms}) != 1:
        raise ValueError(
            'Expected a verified rectangular center hull with uniform spheres'
        )
    checked = CheckedTopology(model, proof)
    if checked.result['certificate_sha256'] != digest:
        raise ValueError('The independent power-cell identity changed')
    # Use only vertices admitted by the independent checker. At a strict
    # interior maximum the active nearest sites surround the witness, which
    # forces the point to be a vertex of their common Voronoi incidence.
    witnesses = {
        decode_point(row['vertices'][i])
        for row in proof['cells']
        for i in row.get('free_vertices', ())
    }
    maxima = []
    n = 0
    for p in sorted(witnesses):
        if not all(
            a < c < b
            for a, c, b in zip(model.domain.lower, p, model.domain.upper, strict=True)
        ):
            continue
        n += 1
        distances = [(_squared(p, a.center), a) for a in model.atoms]
        clearance = min(d for d, _ in distances)
        tied = [a for d, a in distances if d == clearance]
        vectors = [
            (a.center[0] - p[0], a.center[1] - p[1], a.center[2] - p[2]) for a in tied
        ]
        if encloses_witness(vectors):
            maxima.append(
                dict(
                    position_nm=list(map(str, p)),
                    squared_distance_nm2=str(clearance),
                    nearest_atom_indices=sorted(a.source_id for a in tied),
                )
            )
    return dict(
        status='interior_maxima' if maxima else 'no_trapping',
        interior_free_vertices=n,
        maxima=maxima,
        topology_sha256=digest,
    )
