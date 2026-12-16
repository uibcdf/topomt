"""Analytic departure bounds and all-atom approach paths in the window U."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise

from devtools.benchlab import u_section_reference as base
from devtools.benchlab import u_tilt_reference as tilt
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free

PLAN = base.PLAN.with_name('u_departure_protocol.md')
PROTOCOL = '25ebcd8bf463949413014775e9e2751b61d4c2263e29511676d556a1a1084dd0'
PARENT = 'b6761f1552c3bb02f91be01af71f38e1a646305c393985fd709f32fe5897ec7f'
EPS = F(1, 2**40)
CROSSBAR = F('0.6')


def stations() -> dict:
    """Use a normal with unit vertical coefficient throughout the study."""
    positions = {
        f'{arm}/{height}/horizontal': (point([x, 0, F(height) / 10]), F(0))
        for arm, x in (('left', -base.X), ('right', base.X))
        for height in ('5.5', '6', '7.5')
    }
    for name, m in (('low', F(1, 16)), ('high', F(1, 4))):
        positions['left/5.5/' + name] = (point([-base.X, 0, tilt.START]), m)
    return positions


def _witness(model, path, offset, slope, attained):
    # Convexity puts the largest absolute departure on each edge at an end.
    x, _, z = path[0]
    norm = _sqrt(1 + slope * slope, 128)
    d = offset / norm
    height = max(abs(w - z - slope * (u - x)) for u, _, w in path)
    if not all(segment_is_free(model, p, q) for p, q in pairwise(path)):
        raise ValueError('Obstructed approach')
    if not all(abs(u) < base.SIDE and 0 < w < base.TOP for u, _, w in path[:-1]):
        raise ValueError('Earlier hull contact')
    if attained:
        if height != offset.upper or offset.lower != height:
            raise ValueError('Unproved attainment')
    elif not offset.upper < height < offset.lower + 10 * EPS:
        raise ValueError('Approach outside the target tolerance')
    return dict(
        distance_nm=[str(d.lower), str(d.upper)],
        attained=attained,
        witness_distance_upper_nm=str((_exact(height) / norm).upper),
        path_nm=[list(map(str, p)) for p in path],
    )


def _terminal(model, p, m, h, arm):
    # Along the upper face the next inner row limits x from above.
    x = -base.X if arm == 'left' else base.X
    right = F(0) if arm == 'left' else base.SIDE
    if m:
        limit = _exact(right) - h
        x = limit.lower - EPS
        bound = _exact(base.TOP - p[2]) - _exact(m) * (limit - _exact(p[0]))
    else:
        bound = _exact(base.TOP - p[2])
    path = [
        p,
        point([p[0], 0, CROSSBAR]),
        point([x, 0, CROSSBAR]),
        point([x, 0, base.TOP]),
    ]
    return _witness(model, path, bound, m, not m)


def _window(model, p, m, h):
    x, _, z = p
    y = z
    offset = _exact(0)
    if not m:
        if z < F(0.3) + h.lower:
            offset = _exact(F(0.3) - z) + h
            y = z + offset.upper + EPS
        elif x < 0 and z > base.SIDE - h.lower:
            offset = _exact(z - base.SIDE) + h
            y = z - offset.upper - EPS
    elif m == F(1, 4):
        # Tangency to the central row on the lower plane blocks the
        # entire slab at the foot, since its upper plane stays below that row.
        norm = _sqrt(1 + m * m, 128)
        offset = h * norm - _exact(base.SIDE - z + m * x)
        foot = h * _exact(m) / norm
        top = _exact(z) + _exact(m) * (foot - _exact(x)) + offset
        if offset.lower <= 0 or top.upper >= base.SIDE or foot.upper >= base.SIDE:
            raise ValueError('Unproved inclined barrier')
        y = z - offset.upper - EPS
    path = [p, point([x, 0, y]), point([base.SIDE, 0, y + m * (base.SIDE - x)])]
    return _witness(model, path, offset, m, not offset.upper)


def predict(model: Model) -> dict:
    """Bound the infimum and test a feasible path to each physical mouth."""
    if (
        sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL
        or model.digest != base.model('window').digest
    ):
        raise ValueError('Changed control or plan')
    # These rows and the full outer grids certify the barriers across y.
    tilt.band(model)
    a = F(0.15)
    if not {(x, y, base.TOP) for x in (0, base.SIDE) for y in (-a, a)} <= {
        atom.center for atom in model.atoms
    }:
        raise ValueError('Missing upper barrier')
    h = _sqrt((model.atoms[0].radius + model.probe) ** 2 - a * a, 128)
    if 2 * h.lower <= base.TOP - base.SIDE:
        raise ValueError('Gap above central row')
    return {
        label: dict(
            left=_terminal(model, p, m, h, 'left'),
            right=_terminal(model, p, m, h, 'right'),
            side=_window(model, p, m, h),
        )
        for label, (p, m) in stations().items()
    }
