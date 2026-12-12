"""Bound the centered second moments of a free planar section."""

from fractions import Fraction
from math import lcm

from devtools.benchlab.chamber_boundary_area import Disk
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt

Rectangle = tuple[Fraction, Fraction, Fraction, Fraction]


def integrate(
    limits: Rectangle, disks: tuple[Disk, ...], *, depth: int
) -> tuple[list[_Interval], Rectangle | None]:
    """Enclose integrals of 1, x, y, x², y² and xy, and the support outside disks."""
    left, right, bottom, top = limits
    if depth < 0 or left >= right or bottom >= top or any(q <= 0 for _, _, q in disks):
        raise ValueError('Expected a rectangle, positive disks and nonnegative depth')
    scale = (1 << depth) * lcm(
        *(x.denominator for x in limits),
        *(x.denominator for disk in disks for x in disk),
    )
    circles = [(int(x * scale), int(y * scale), int(q * scale**2)) for x, y, q in disks]
    x0, x1, y0, y1 = (int(x * scale) for x in limits)
    box = [x1, x0, y1, y0]
    lower, upper = [0] * 6, [0] * 6
    stack = [(x0, x1, y0, y1, circles, depth)]
    while stack:
        a, b, c, d, obstacles, level = stack.pop()
        arcs = []
        covered = False
        for x, y, q in obstacles:
            if max(a - x, x - b, 0) ** 2 + max(c - y, y - d, 0) ** 2 >= q:
                continue
            if max(abs(a - x), abs(b - x)) ** 2 + max(abs(c - y), abs(d - y)) ** 2 <= q:
                covered = True
                break
            arcs.append((x, y, q))
        if covered:
            continue
        if arcs and level:
            mid, split = (a + b) // 2, (c + d) // 2
            for u, v in ((a, mid), (mid, b)):
                for s, t in ((c, split), (split, d)):
                    stack.append((u, v, s, t, arcs, level - 1))
            continue
        box = [min(a, box[0]), max(b, box[1]), min(c, box[2]), max(d, box[3])]
        # Twelve clears all denominators in the rectangle integrals.
        w = 12 * (b - a) * (d - c)
        if arcs:
            products = (a * c, a * d, b * c, b * d)
            lo = (0, w * min(0, a), w * min(0, c), 0, 0, w * min(0, *products))
            hi = (
                w,
                w * max(0, b),
                w * max(0, d),
                w * max(a * a, b * b),
                w * max(c * c, d * d),
                w * max(0, *products),
            )
        else:
            lo = hi = (
                w,
                w * (a + b) // 2,
                w * (c + d) // 2,
                w * (a * a + a * b + b * b) // 3,
                w * (c * c + c * d + d * d) // 3,
                w * (a + b) * (c + d) // 4,
            )
        for i in range(6):
            lower[i] += lo[i]
            upper[i] += hi[i]
    result = []
    for i, power in enumerate((2, 3, 3, 4, 4, 4)):
        unit = 12 * scale**power
        result.append(_Interval(Fraction(lower[i], unit), Fraction(upper[i], unit)))
    if not upper[0]:
        return result, None
    xmin, xmax, ymin, ymax = (Fraction(n, scale) for n in box)
    return result, (xmin, xmax, ymin, ymax)


def elongation(raw: list[_Interval]) -> _Interval | None:
    """Bound the covariance eigenvalue contrast, cancelling the common area²."""
    area, x, y, xx, yy, xy = raw
    a, b, c = area * xx - x.square(), area * yy - y.square(), area * xy - x * y
    trace = a + b
    if area.lower <= 0 or trace.lower <= 0:
        return None
    gap2 = (a - b).square() + _exact(4) * c.square()
    gap = _Interval(_sqrt(gap2.lower, 128).lower, _sqrt(gap2.upper, 128).upper)
    return (gap / trace).clip(Fraction(0), Fraction(1))


def quarter_turn(
    box: Rectangle, disks: tuple[Disk, ...], half: Fraction
) -> tuple[Fraction, Fraction] | None:
    """Prove rotational symmetry of a bounded patch, including shifted patches."""

    def touches(disk, bounds):
        x, y, q = disk
        a, b, c, d = bounds
        return max(a - x, x - b, 0) ** 2 + max(c - y, y - d, 0) ** 2 <= q

    active = {disk for disk in disks if touches(disk, box)}
    if not active:
        return None
    u, v = (sum((d[i] for d in active), Fraction()) / len(active) for i in (0, 1))
    if {(u + v - y, v - u + x, q) for x, y, q in active} != active:
        return None
    # Every free point lies in the outer box. Its images must stay in the
    # square and must escape every disk left out of the symmetry test.
    inactive = set(disks) - active
    a, b, c, d = box
    for _ in range(4):
        if max(-a, b, -c, d) >= half or any(
            touches(disk, (a, b, c, d)) for disk in inactive
        ):
            return None
        a, b, c, d = u + v - d, u + v - c, v - u + a, v - u + b
    return u, v
