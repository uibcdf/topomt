"""Test straight access from a fixed exposed course to matched necks."""

from fractions import Fraction as F

from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import terminal_reference as end
from devtools.benchlab.folded_course_transfer import triangle_distance2
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt


def direct_fraction(case: str, probe: F) -> _Interval:
    """Bound the fraction of the course with a clear segment to the neck center."""
    if (
        case not in ('terminal', 'lateral', 'larger_terminal')
        or probe not in PROBES[:2]
    ):
        raise ValueError('Compare the matched open necks')
    model = fixture(case, probe)
    points = (lateral if case == 'lateral' else end).positions()
    triangle = [points[k] for k in ('west', 'east', 'neck')]
    # The union of all center-directed segments is exactly this triangle.
    blockers = {
        a.center
        for a in model.atoms
        if triangle_distance2(a.center, *triangle) <= (a.radius + probe) ** 2
    }
    if case != 'lateral':
        if blockers:
            raise ArithmeticError('The end approach has an obstruction')
        return _exact(1)
    if blockers != {(sign * H, 2 * H, -H) for sign in (-1, 1)}:
        raise ArithmeticError('Unexpected lateral approach geometry')
    # At signed longitudinal coordinate u (in pitches), the closer
    # of the two sites has squared segment distance 17/(17+4u²).
    # The perpendicular foot is inside for 0 < |u| <= 2. At zero
    # the nearest point is the gate itself. Equality blocks access.
    q = (probe / H + F(1, 2)) ** 2
    return _sqrt(17 * (1 - q) / (16 * q), 96)


def endpoints_blocked(probe: F) -> bool:
    """Exclude every straight segment from either end to the open lateral patch."""
    if probe not in PROBES[:2]:
        raise ValueError('Expected an open lateral neck')
    lateral.check_neck(fixture('lateral', probe))
    q = (probe / H + F(1, 2)) ** 2
    # Let m be the greater transverse offset from the vacancy in pitches.
    # Other tiles are covered. On [b, 1/2], (1-m)^2+m^2 <= (1-b)^2+b^2
    # bounds the distance squared to a cardinal neighbor. Thus m < b.
    b = F(1, 6)
    if q <= F(1, 2) or (1 - b) ** 2 + b * b > q:
        raise ArithmeticError('The aperture exceeds the registered bounding square')
    # Three quarters from either end to any target in that square,
    # the center lies inside the nearer of the two side spheres.
    dx = F(1, 2) + 3 * b / 4
    dz = F(1, 8) + 3 * b / 4
    return dx * dx + F(1, 4) + dz * dz <= q


def routes(case: str, probe: F) -> dict:
    """Supply five direct paths and two turns along the course to the same target."""
    fraction = direct_fraction(case, probe)
    points = (lateral if case == 'lateral' else end).positions()
    gate = points['neck']
    paths = {}
    for u in range(-2, 3):
        start = point((u * H, 0, -H / 2))
        if fraction.lower < abs(u) / F(2) < fraction.upper:
            raise ArithmeticError('Unresolved position on the course')
        clear = case != 'lateral' or abs(u) < 2 * fraction.lower
        paths[f'direct_{u}'] = ([start, gate], clear)
        if abs(u) == 2:
            paths[f'via_middle_{u}'] = ([start, points['middle'], gate], True)
    return paths
