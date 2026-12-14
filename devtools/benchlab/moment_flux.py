"""Signed free-volume moments via divergence and exact power-face boundaries.

See devguide/DFND/local_moments.md for both divergence identities. Even
a plane through the owner center can carry first and second moment flux.
"""

from fractions import Fraction as F

from devtools.benchlab.junction_profiles import _clipped_power_cells
from devtools.benchlab.moment_bounds import PAIRS, ZERO, require_width
from devtools.benchlab.probe_access_volumes import _domain, _faces_and_volume
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import (
    _exact,
    _Interval,
    _outward,
    _sqrt,
)
from devtools.reference_validator.verify.edge_volume import (
    _angle,
    _positive_sqrt,
    triangle_flux,
)
from devtools.reference_validator.verify.geometry import _squared
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import ProbeAtlas, cross, dot, sub

BITS = 256
LIMIT = F(1, 10**12)
ORIGIN = point((0, 0, 0))


def add(left: tuple, right: tuple) -> tuple[_Interval, ...]:
    """Sum raw moment vectors about the same origin."""
    return tuple(a + b for a, b in zip(left, right, strict=True))


def translate(values: tuple, shift: tuple) -> tuple[_Interval, ...]:
    """Translate from the old origin to a new one using old minus new."""
    v = values[0]
    m = values[1:4]
    h = point(shift)
    first = [m[i] + v * _exact(h[i]) for i in range(3)]
    second = [
        entry + m[j] * _exact(h[i]) + m[i] * _exact(h[j]) + v * _exact(h[i] * h[j])
        for entry, (i, j) in zip(values[4:], PAIRS, strict=True)
    ]
    return (v, *first, *second)


def _outside(low, high, cut2):
    # v is affine along the segment. Decide existence by squared rational
    # comparisons even when the two algebraic cuts round to the same value.
    if cut2 <= 0:
        yield _exact(low), _exact(high)
        return
    root = _sqrt(cut2, BITS)
    if low < 0 and low**2 > cut2:
        yield (
            _exact(low),
            (_exact(high) if high < 0 and high**2 >= cut2 else _exact(0) - root),
        )
    if high > 0 and high**2 > cut2:
        yield (_exact(low) if low > 0 and low**2 >= cut2 else root), _exact(high)


def _edge_terms(a, b, d, k):
    """Integrate the planar radial field and the potential squared over an edge."""
    area = tangent = _exact(0)
    for low, high in _outside(b, b + a, -a * (d + k)):
        # v = b + a*t. The projected radius squared is d + v²/a.
        p0 = high - low
        p2 = (high.square() * high - low.square() * low) / _exact(3 * a)
        p4 = (high.square().square() * high - low.square().square() * low) / _exact(
            5 * a * a
        )
        tangent += p4 + p2 * _exact(2 * (d + k)) + p0 * _exact((d + k) ** 2)
        if d == 0:
            # The projected line passes through the pole. The oriented
            # radial coefficient vanishes, but the tangential term survives.
            continue
        area += p2 + p0 * _exact(d + 2 * k)
        if k < 0:
            ad = _positive_sqrt(a * d, BITS)
            angle = _angle(high / ad, BITS) - _angle(low / ad, BITS)
            area += _exact(k * k * a) * angle / ad
    return area / _exact(8 * a), tangent / _exact(8 * a)


def _planar(center, radius, triangle, normal):
    n2 = dot(normal, normal)
    alpha = dot(sub(triangle[0], center), normal)
    h2 = alpha * alpha / n2
    k = h2 - radius**2
    area = _exact(0)
    tangent = [_exact(0)] * 3
    for p, q in zip(triangle, triangle[1:] + triangle[:1], strict=True):
        y, edge = sub(p, center), sub(q, p)
        conormal = cross(edge, normal)
        a, b = dot(edge, edge), dot(y, edge)
        det = dot(y, conormal)
        d = det**2 / (n2 * a)
        radial, potential = _edge_terms(a, b, d, k)
        area += radial * _exact(det / n2)
        for j in range(3):
            tangent[j] += potential * _exact(conormal[j] / n2)
    # Both face integrals are divided by |normal| until multiplication
    # by a component of the unnormalized oriented normal below.
    first = [tangent[j] + area * _exact(alpha * normal[j] / n2) for j in range(3)]
    return area, first


def triangle_moments(
    center: tuple, radius: F, triangle: tuple
) -> tuple[_Interval, ...]:
    """Return ten signed fluxes about the owner center for one oriented face."""
    a, b, c = triangle
    normal = cross(sub(b, a), sub(c, a))
    if not any(normal) or all(_squared(p, center) <= radius**2 for p in triangle):
        return ZERO
    v = triangle_flux(center, radius, triangle, BITS)
    area, first = _planar(center, radius, triangle, normal)
    m = [area * _exact(x) for x in normal]
    g = [first[j] * _exact(normal[i]) for i, j in PAIRS]
    correction = (g[0] + g[3] + g[5] - v * _exact(radius**2)) / _exact(5)
    second = [
        val - correction if i == j else val
        for val, (i, j) in zip(g, PAIRS, strict=True)
    ]
    return tuple(_outward(v, BITS) for v in (v, *m, *second))


def power_pieces(model: Model, atlas: ProbeAtlas | None, raw: tuple):
    """Yield oriented cells with their owner ball and verify the geometric coverage."""
    scale = atlas.scale if atlas is not None else 1
    _, expected = _faces_and_volume(raw, scale)
    if not expected:
        return
    cells = _clipped_power_cells(atlas, raw) if atlas is not None else [(None, raw)]
    covered = F()
    for i, cell in cells:
        faces, volume = _faces_and_volume(cell, scale)
        if volume:
            covered += volume
            center = model.atoms[i].center if i is not None else ORIGIN
            radius = model.atoms[i].radius + model.probe if i is not None else F()
            yield center, radius, faces
    if expected != covered:
        raise ArithmeticError('Incomplete power-cell coverage')


@attributed('geometry', route='benchlab', retain=False)
def integrate(
    model: Model, section: Box | None = None, *, origin: tuple = ORIGIN
) -> tuple[_Interval, ...]:
    """Bound unnormalized allowed-center moments on a finite clipped domain."""
    atlas = (
        ProbeAtlas(
            [a.center for a in model.atoms],
            [a.radius for a in model.atoms],
            model.probe,
        )
        if model.atoms
        else None
    )
    raw = _domain(model, atlas.scale if atlas is not None else 1, section)
    total = ZERO
    for center, radius, faces in power_pieces(model, atlas, raw):
        part = ZERO
        for face in faces:
            for i in range(1, len(face) - 1):
                tri = (face[0], face[i], face[i + 1])
                part = add(part, triangle_moments(center, radius, tri))
        total = add(total, translate(part, sub(center, point(origin))))
    require_width(total, LIMIT)
    return total
