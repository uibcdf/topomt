"""Predict oblique access in the side-window U by segments and full-width barriers."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product

from devtools.benchlab import u_section_reference as base
from devtools.benchlab.aperture_study import normal
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    point_is_free,
    segment_is_free,
)

PLAN = base.PLAN.with_name('u_tilt_protocol.md')
PROTOCOL = 'adde6aed39beb9d680701c2a25dd7adba84598e393934ceb98f72e449c44f2d2'
PARENT = 'f35bdf22c87032e6e265fa2693fe08c0fe0852742f5fcb18e66b1e187cd6a702'
PREDICTIONS = 'daf1c47425706d19a857f16e8eb4f7769185de9f3fd42f017c9b0b725afdbcda'
START = F('0.55')
MAX_SLOPE = F(1, 4)


def _root(offset, run, h2, increasing):
    # The signed clearance uses (offset + m * run) / sqrt(1 + m²).
    # Its derivative has the sign of run - m * offset.
    def clear(m):
        return (offset + m * run) ** 2 > h2 * (1 + m**2)

    lo, hi = F(0), MAX_SLOPE
    if min(offset, offset + hi * run) <= 0 or not (run < 0 or run > hi * offset):
        raise ValueError('Unproved monotonic clearance')
    if clear(lo) == increasing or clear(hi) != increasing:
        raise ValueError('Expected one crossing')
    for _ in range(40):
        mid = (lo + hi) / 2
        if clear(mid) == increasing:
            hi = mid
        else:
            lo = mid
    m = _Interval(lo, hi)
    # On the first bevel, tan(tilt) = d / (s + a + d), d = (s-a)/sqrt(2).
    t = _sqrt(F(2), 128) * m / (_exact(1) - m)
    span = _exact(START - F('0.51')) * (_exact(1) + t) / (_exact(1) - t)
    if span.upper > START - F('0.51') + F('0.06') * _sqrt(F(2), 128).lower:
        raise ValueError('Secant left the bevel')
    return dict(
        slope=[str(lo), str(hi)], half_span_nm=[str(span.lower), str(span.upper)]
    )


def _walls(model, radius, a):
    # Verify the full grid on both outer faces. Use its true largest
    # spacings, since three binary64 inner half-spacings need not equal
    # the received outer coordinate.
    wall = F(0.45)
    grid = {atom.center for atom in model.atoms if abs(atom.center[1]) == wall}
    xs = sorted({p[0] for p in grid})
    zs = sorted({p[2] for p in grid})
    if (
        not grid
        or grid != set(product(xs, (-wall, wall), zs))
        or (xs[0], xs[-1], zs[0], zs[-1]) != (-base.SIDE, base.SIDE, 0, base.TOP)
    ):
        raise ValueError('Incomplete outer grid')
    limit = (wall - 2 * a) ** 2 + sum(
        max(v - u for u, v in pairwise(seq)) ** 2 / 4 for seq in (xs, zs)
    )
    if limit > radius**2:
        raise ValueError('Unproved outer coverage')


def band(model: Model) -> dict:
    """Bracket the two changes in access for slopes from zero to one quarter."""
    x0, end = -base.X, base.SIDE
    a = F(0.15)
    lip, center = (end, F(0.3)), (F(0), F(0.9))
    (radius,) = {atom.radius + model.probe for atom in model.atoms}
    h2 = radius**2 - a**2
    # For a projected obstruction the paired balls cover at least [-2a,2a]
    # in y. The outer rows complete a barrier to both faces of the hull.
    _walls(model, radius, a)
    required = {(x, y, z) for x, z in (lip, center) for y in (-a, a)}
    if not required <= {atom.center for atom in model.atoms}:
        raise ValueError('Incomplete barrier row')
    zmax = START + MAX_SLOPE * (end - x0)
    for atom in model.atoms:
        x, y, z = atom.center
        if (x, z) in (lip, center) and abs(y) == a:
            continue
        distance2 = (
            max(x0 - x, 0, x - end) ** 2 + y**2 + max(START - z, 0, z - zmax) ** 2
        )
        if distance2 <= radius**2:
            raise ValueError('Additional atom in the swept rectangle')
    # Closest point offset along x is (dx + m*dz)/(1+m²).
    if (
        end - x0 + MAX_SLOPE * (lip[1] - START) <= 0
        or -x0 + MAX_SLOPE * (center[1] - START) >= end - x0
    ):
        raise ValueError('Unproved projection onto the segment')
    return dict(
        lip=_root(START - lip[1], end - x0, h2, True),
        central=_root(center[1] - START, x0, h2, False),
    )


def _barrier(model, p, q):
    # Any path in this plane to the same hull edge must pass every
    # intermediate x. Require a covered y-line even for a blocked endpoint.
    dx, dz = q[0] - p[0], q[2] - p[2]
    for atom in model.atoms:
        a, _, b = atom.center
        t = max(0, min(1, ((a - p[0]) * dx + (b - p[2]) * dz) / (dx * dx + dz * dz)))
        x, z = p[0] + t * dx, p[2] + t * dz
        if (x - a) ** 2 + atom.center[1] ** 2 + (z - b) ** 2 <= (
            atom.radius + model.probe
        ) ** 2 and base._covered(model, x, z):
            return [str(x), str(z)]
    raise ValueError('Missing full-width barrier')


def predict(model: Model, p: tuple, n: tuple) -> dict:
    """Determine the actual endpoints of this cut and prove access or exclusion."""
    x, y, z = p
    if y or n[1] or not n[2] or not point_is_free(model, p):
        raise ValueError('Unsupported station or normal')
    m = F(-n[0], n[2])
    ends = []
    for u in (-base.SIDE, base.SIDE):
        v = z + m * (u - x)
        if not 0 <= v <= base.TOP:
            v = min(base.TOP, max(F(0), v))
            u = x + (v - z) / m
        q = point([u, 0, v])
        entry: dict = dict(endpoint_nm=list(map(str, q)), opening=None, barrier_nm=None)
        if not point_is_free(model, q):
            if not base._covered(model, u, v):
                raise ValueError('Missing hull barrier')
            entry['barrier_nm'] = [str(u), str(v)]
        else:
            if v == base.TOP:
                entry['opening'] = 'left' if u < 0 else 'right'
            elif u == base.SIDE:
                entry['opening'] = 'side'
            else:
                raise ValueError('Unexpected opening')
            if not segment_is_free(model, p, q):
                entry['barrier_nm'] = _barrier(model, p, q)
        ends.append(entry)
    return dict(
        position_nm=list(map(str, p)),
        normal=list(n),
        ends=ends,
        present=sorted(e['opening'] for e in ends if e['opening']),
        reachable=sorted(
            e['opening'] for e in ends if e['opening'] and e['barrier_nm'] is None
        ),
    )


def _secant(path, z, divisor):
    # Measure from the nearer terminal, reversing the path for the right arm.
    lengths = [_sqrt(_squared(a, b), 128) for a, b in pairwise(path)]
    span = sum(lengths, _exact(0)) / _exact(divisor)

    def endpoint(target):
        if target.upper <= 0:
            return path[0]
        for (a, b), length in zip(pairwise(path), lengths, strict=True):
            if target.upper <= length.lower and target.lower >= 0:
                t = target / length
                if (t.upper - t.lower) * length.upper > F(1, 10**12):
                    raise ValueError('Unresolved arc position')
                return point([u + t.lower * (v - u) for u, v in zip(a, b, strict=True)])
            target -= length
        raise ValueError('Unresolved secant endpoint')

    s = _exact(base.TOP - z)
    return normal(
        [dict(position=endpoint(s - span)), dict(position=endpoint(s + span))], 0, 1
    )


def trials(model: Model, path: list) -> dict:
    """Keep the paired stations, terminal stress tests and angular controls distinct."""
    if sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL or path != base.path(model):
        raise ValueError('Changed U design or route')
    rows = {}
    for arm, line in (('left', path), ('right', path[::-1])):
        for height in ('5.1', '5.5', '6', '7.5', '9.5', '11.9'):
            z = F(height) / 10
            station = point([line[0][0], 0, z])
            key = f'{arm}/{height}/'
            rows[key + 'horizontal'] = predict(model, station, (0, 0, 1))
            for divisor in (16, 8, 3) if height == '11.9' else (16, 8):
                rows[key + f'L{divisor}'] = predict(
                    model, station, _secant(line, z, divisor)
                )
    slopes = dict(low=F(1, 16), high=MAX_SLOPE)
    for name, row in band(model).items():
        a, b = map(F, row['slope'])
        slopes[name + '-'] = a - F(1, 2**32)
        slopes[name + '+'] = b + F(1, 2**32)
    for key, m in slopes.items():
        rows['left/5.5/' + key] = predict(
            model, point([-base.X, 0, START]), (-m.numerator, 0, m.denominator)
        )
    return rows
