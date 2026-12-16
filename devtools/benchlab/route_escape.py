"""Shoot exact finite rays in a route section on small BenchLab controls."""

from fractions import Fraction as F
from math import gcd, lcm

from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.polytope import _cross, _integer_coordinates


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _primitive(v):
    values, _ = _integer_coordinates(v)
    g = gcd(*values)
    if not g:
        raise ValueError('A ray needs a nonzero direction')
    return tuple(x // g for x in values)


def frame(n: tuple) -> tuple:
    """Choose two signed transverse axes with deterministic roll on exact ties."""
    n = _primitive(point(n))
    k = min(range(3), key=lambda j: abs(n[j]))
    u = _primitive(_cross(n, tuple(int(i == k) for i in range(3))))
    v = _primitive(_cross(n, u))
    return tuple(sorted(tuple(sign * x for x in d) for d in (u, v) for sign in (1, -1)))


def projected(p: tuple, n: tuple, q: tuple) -> tuple | None:
    """Return the primitive direction of a projected witness or None on the normal."""
    offset = tuple(b - a for a, b in zip(p, q, strict=True))
    norm, height = _dot(n, n), _dot(n, offset)
    if not norm:
        raise ValueError('Zero normal')
    d = tuple(norm * x - height * y for x, y in zip(offset, n, strict=True))
    return _primitive(d) if any(d) else None


class Station:
    """Reuse exact ball offsets and hull slacks across directions at one point."""

    def __init__(self, model: Model, p: tuple):
        self.model = model
        self.p = point(p)
        sites = [(*a.center, a.radius + model.probe) for a in model.atoms]
        self.scale = s = lcm(*(x.denominator for row in [self.p, *sites] for x in row))
        self.origin = origin = tuple(int(x * s) for x in self.p)
        self.planes = [
            (h[:3], h[3] * s - _dot(h, origin)) for h in domain_planes(model)
        ]
        if any(slack <= 0 for _, slack in self.planes):
            raise ValueError('Station must be strictly inside the hull')
        self.balls = []
        for site in sites:
            delta = tuple(int(site[j] * s) - origin[j] for j in range(3))
            power = _dot(delta, delta) - int(site[3] * s) ** 2
            if power <= 0:
                raise ValueError('Station must clear every expanded atom')
            self.balls.append((delta, power))

    def shoot(self, d: tuple) -> tuple | None:
        """Return the first hull crossing only if the entire segment is free."""
        if len(d) != 3 or not any(d) or any(type(x) is not int for x in d):
            raise ValueError('Expected a nonzero integer direction')
        # Along origin + t*d the first hull plane gives t = a/b.
        a, b = 1, 0
        for n, slack in self.planes:
            den = _dot(n, d)
            if den > 0 and slack * b < a * den:
                a, b = slack, den
        norm = _dot(d, d)
        for offset, power in self.balls:
            u = _dot(d, offset)
            if u <= 0 or power * norm > u * u:
                continue
            # The closest point on the infinite ray can be beyond the hull.
            if u * b <= norm * a or power * b * b + norm * a * a <= 2 * u * a * b:
                return None
        return tuple(
            F(x * b + a * t, self.scale * b)
            for x, t in zip(self.origin, d, strict=True)
        )


def candidates(model: Model, p: tuple, n: tuple, witnesses: dict[int, tuple]) -> dict:
    """Shoot distinct directions and retain their sources before locating exits."""
    at = Station(model, p)
    basis = frame(n)
    sources: dict[tuple, list[int]] = {d: [] for d in basis}
    skipped = []
    for pid, q in sorted(witnesses.items()):
        d = projected(p, n, q)
        if d is None:
            skipped.append(pid)
        else:
            sources.setdefault(d, []).append(pid)
    rows = []
    for d, ids in sources.items():
        end = at.shoot(d)
        rows.append(
            dict(
                direction=list(d),
                frame=d in basis,
                patches=ids,
                exit_nm=None if end is None else list(map(str, end)),
            )
        )
    return dict(
        position_nm=list(map(str, p)), normal=list(n), skipped=skipped, rays=rows
    )
