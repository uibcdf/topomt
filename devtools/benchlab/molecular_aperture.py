"""Check an entire atomic triangle at a fixed probe, including mixed radii."""

from fractions import Fraction

from devtools.benchlab.junction_reference import _clip
from devtools.reference_validator.model import Model
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _canonical, _cross, _dot


def _maximum(vertices, atoms, probe):
    """Maximize the lower envelope of the selected squared powers."""
    sites = [(a.center, (a.radius + probe) ** 2) for a in atoms]
    candidates: list[tuple[Fraction, tuple]] = []
    for i, (center, threshold) in enumerate(sites):
        polygon = vertices
        for j, (other, weight) in enumerate(sites):
            if i == j:
                continue
            normal = [2 * (b - a) for a, b in zip(center, other, strict=True)]
            offset = _dot(other, other) - weight - _dot(center, center) + threshold
            polygon = _clip(polygon, _canonical((*normal, offset)))
            if not polygon:
                break
        # On this polygon the minimum power is the owner's convex
        # quadratic. Its maximum is attained at a polygon vertex.
        candidates.extend((_squared(p, center) - threshold, p) for p in polygon)
    return max(candidates)


def face_witness(model: Model, face: tuple, probe: Fraction) -> tuple | None:
    """Find a strict free point on a triangle or certify complete coverage."""
    atoms = {a.source_id: a for a in model.atoms}
    if len(face) != 3 or len(set(face)) != 3 or probe < 0:
        raise ValueError('Expected a triangle and a nonnegative probe')
    vertices = [atoms[i].center for i in sorted(face)]
    edges = [
        tuple(b - a for a, b in zip(vertices[0], v, strict=True)) for v in vertices[1:]
    ]
    if not any(_cross(edges[0], edges[1])):
        raise ValueError('Degenerate triangle')
    active = set(face)
    while len(active) <= 32:
        score, p = _maximum(vertices, [atoms[i] for i in sorted(active)], probe)
        if score <= 0:
            # Coverage by a subset suffices even for exact tangency.
            return None
        blockers = {
            i
            for i, a in atoms.items()
            if _squared(p, a.center) <= (a.radius + probe) ** 2
        }
        if not blockers:
            return p
        if active & blockers:
            raise ArithmeticError('Power maximum violates a selected exclusion')
        active.update(blockers)
    raise ValueError('Triangle requires more than 32 active sites')


def face_interval(model: Model, face: tuple) -> list[float]:
    """Bound the largest probe radius on a selected face in angstroms."""
    # Integer endpoints in millionths of an angstrom. Each new probe
    # requires new power planes because the radii can be different.
    low, high = 0, 16_000_000
    scale = 10_000_000
    if (
        face_witness(model, face, Fraction(0)) is None
        or face_witness(model, face, Fraction(high, scale)) is not None
    ):
        raise ValueError('Selected aperture lies outside the study bracket')
    while high - low > 1:
        middle = (low + high) // 2
        if face_witness(model, face, Fraction(middle, scale)) is None:
            high = middle
        else:
            low = middle
    return [low / 1e6, high / 1e6]


def face_inventory(model: Model, records: list) -> dict:
    """Compare each original mouth triangle with the restricted free openings."""
    reported = {tuple(f) for r in records for m in r['reported'] for f in m}
    observed = {tuple(f) for r in records for m in r['observed'] for f in m}
    free = {}
    for f in sorted(reported):
        witness = face_witness(model, f, model.probe)
        if witness is not None:
            free[f] = list(map(str, witness))
    if free.keys() != observed:
        raise ArithmeticError('Complete triangle test and carrier restriction differ')
    return dict(
        covered=sorted(reported - free.keys()),
        free=[dict(triangle=f, witness_nm=p) for f, p in free.items()],
    )
