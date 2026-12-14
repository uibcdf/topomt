"""Independent box bounds for ten unnormalized spatial moments of a hard probe."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import lcm

from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_contracts import bounding_box, domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval

PAIRS = tuple(combinations_with_replacement(range(3), 2))
ORDER = ('V', 'x', 'y', 'z', 'xx', 'xy', 'xz', 'yy', 'yz', 'zz')
DEGREES = (3, 4, 4, 4, 5, 5, 5, 5, 5, 5)
ZERO = (_exact(0),) * len(ORDER)
SIGNS = tuple(product((-1, 1), repeat=3))


@dataclass(frozen=True)
class CellBounds:
    """Whole-support intervals and the subdivision work that produced them."""

    values: tuple[_Interval, ...]
    visited: int
    uncertain: int
    truncated: bool


def require_width(values: tuple[_Interval, ...], limit: Fraction) -> None:
    """Enforce absolute widths for each entry at the fixed length scale of 1 nm."""
    for name, interval in zip(ORDER, values, strict=True):
        if interval.upper - interval.lower > limit:
            raise ArithmeticError(f'Unresolved width for {name}')


def _intersect(model, section):
    box = bounding_box(model)
    if section is None:
        return box
    lo = point([max(x, y) for x, y in zip(box.lower, section.lower, strict=True)])
    hi = point([min(x, y) for x, y in zip(box.upper, section.upper, strict=True)])
    return Box(lo, hi) if all(a < b for a, b in zip(lo, hi, strict=True)) else None


def _constraints(model, box, depth):
    # Integer ticks make the clearance predicates and the moment sums exact.
    numbers = [*box.lower, *box.upper]
    for atom in model.atoms:
        numbers.extend((*atom.center, atom.radius + model.probe))
    scale = lcm(*(v.denominator for v in numbers)) << (depth + 1)

    def ticks(values):
        return tuple(int(x * scale) for x in values)

    low, high = ticks(box.lower), ticks(box.upper)
    mid = tuple((a + b) // 2 for a, b in zip(low, high, strict=True))
    half = tuple((b - a) // 2 for a, b in zip(low, high, strict=True))
    balls = [
        (*ticks(a.center), int((a.radius + model.probe) * scale) ** 2)
        for a in model.atoms
    ]
    planes = (
        []
        if isinstance(model.domain, Box)
        else [(a, b, c, d * scale) for a, b, c, d in domain_planes(model)]
    )
    return scale, mid, half, planes, balls


def _active(mid, half, planes, balls):
    """Drop inactive constraints for descendants, rejecting wholly excluded cells."""
    x, y, z = mid
    u, v, w = half
    near = []
    for a, b, c, d in planes:
        excess = a * x + b * y + c * z - d
        extent = abs(a) * u + abs(b) * v + abs(c) * w
        if excess >= extent:  # At most a zero-measure intersection.
            return None
        if excess > -extent:
            near.append((a, b, c, d))
    cuts = []
    for a, b, c, r2 in balls:
        i, j, k = abs(a - x), abs(b - y), abs(c - z)
        if (i + u) ** 2 + (j + v) ** 2 + (k + w) ** 2 <= r2:
            return None
        if max(i - u, 0) ** 2 + max(j - v, 0) ** 2 + max(k - w, 0) ** 2 <= r2:
            cuts.append((a, b, c, r2))
    return near, cuts


def _add_cell(lo, hi, mid, half, partial):
    # The factor 3 clears the denominator of each diagonal second moment.
    volume = 8 * half[0] * half[1] * half[2]
    if not partial:
        values = [3, *(3 * x for x in mid)]
        values.extend(
            3 * mid[i] * mid[j] + (half[i] ** 2 if i == j else 0) for i, j in PAIRS
        )
        for i, value in enumerate(values):
            lo[i] += value * volume
            hi[i] += value * volume
        return
    # Unknown membership can remove a monomial of either sign. For a square
    # the minimum can occur inside the interval and zero is always admissible.
    axes = [(x - h, x + h) for x, h in zip(mid, half, strict=True)]
    hi[0] += 3 * volume
    for i, (a, b) in enumerate(axes, 1):
        lo[i] += 3 * volume * min(0, a)
        hi[i] += 3 * volume * max(0, b)
    for p, (i, j) in enumerate(PAIRS, 4):
        a, b = axes[i]
        c, d = axes[j]
        if i != j:
            lo[p] += 3 * volume * min(0, a * c, a * d, b * c, b * d)
        hi[p] += 3 * volume * max(0, a * c, a * d, b * c, b * d)


def subdivide(
    model: Model, section: Box | None = None, *, depth: int, max_cells: int = 2_000_000
) -> CellBounds:
    """Enclose the ten integrals over the clipped free set about the origin.

    Keep uncertain cells in the result on reaching either work limit.
    This independent check never assigns them to connected components.
    """
    if type(depth) is not int or not 0 <= depth <= 10:
        raise ValueError('Expected depth between zero and ten')
    if type(max_cells) is not int or not 1 <= max_cells <= 2_000_000:
        raise ValueError('Invalid cell limit')
    box = _intersect(model, section)
    if box is None:
        return CellBounds(ZERO, 0, 0, False)
    scale, middle, widths, planes, balls = _constraints(model, box, depth)
    stack = [(middle, widths, planes, balls, depth)]
    lo, hi = [0] * 10, [0] * 10
    visited = uncertain = 0
    truncated = False
    while stack:
        mid, half, planes, balls, remaining = stack.pop()
        visited += 1
        active = _active(mid, half, planes, balls)
        if active is None:
            continue
        planes, balls = active
        partial = bool(planes or balls)
        if partial and remaining and visited + len(stack) + 8 <= max_cells:
            u, v, w = new_half = tuple(h // 2 for h in half)
            x, y, z = mid
            for i, j, k in SIGNS:
                stack.append(
                    (
                        (x + i * u, y + j * v, z + k * w),
                        new_half,
                        planes,
                        balls,
                        remaining - 1,
                    )
                )
        else:
            uncertain += partial
            truncated |= partial and remaining > 0
            _add_cell(lo, hi, mid, half, partial)
    values = tuple(
        _Interval(Fraction(a, 3 * scale**d), Fraction(b, 3 * scale**d))
        for a, b, d in zip(lo, hi, DEGREES, strict=True)
    )
    return CellBounds(values, visited, uncertain, truncated)
