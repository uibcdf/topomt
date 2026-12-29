"""Independent geometry of four wall heights and entrance conditions."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.benchlab.partly_covered_groove import _squared_distance
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import volume

H = F(1, 4)
PROBES = (F(3, 32), F(1, 8), F(5, 32))
LEVELS = {
    'shallow': (1, 2),
    'deep': (1, 2, 3, 4, 5),
    'boundary': (1, 2, F(25, 8)),
    'slot': (1, 2, 3, 4, 5),
}
PROTOCOL = '368be6782e346c3ddf330f9e802606ca1bf2e275a4a160b33d32ed542b9e003a'
ROOT = Path(__file__).resolve().parents[2]
CASE = ROOT / 'docs/content/benchlab/synthetic/slotted_trench'


def fixture(case: str, probe: F) -> Model:
    """Build the four fixed geometries in nm with source indices in site order."""
    protocol = ROOT / 'devguide/DFND/slotted_trench_controls.md'
    if (
        case not in LEVELS
        or probe not in PROBES
        or sha256(protocol.read_bytes()).hexdigest() != PROTOCOL
    ):
        raise ValueError('Unregistered slotted trench input')
    levels = LEVELS[case]
    top = levels[-1]
    sites = [
        point((3 * H * i / 4, H * j, H * k))
        for i, j, k in product(range(-4, 5), range(-2, 3), (0, *levels))
        if k == 0
        or abs(i) == 4
        or abs(j) == 2
        or (case == 'slot' and k == top and abs(j) == 1)
    ]
    atoms = tuple(Atom(i, p, H / 2) for i, p in enumerate(sites))
    return Model(atoms, probe, Box(sites[0], sites[-1]), PROTOCOL)


def positions(model: Model) -> dict:
    """Keep the same middle station and seven potential exits at every radius."""
    if not isinstance(model.domain, Box):
        raise ValueError('Expected a rectangular hull')
    z = model.domain.upper[2]
    points = {'station': point((0, 0, z - 3 * H / 4)), 'direct': point((0, 0, z))}
    for i in (-5, -3, -1, 1, 3, 5):
        points[f'offset_{i}'] = point((3 * H * i / 8, 0, z))
    return points


def routes(model: Model) -> dict:
    """Keep the station fixed when testing a blocked vertical line."""
    points = positions(model)
    start = points.pop('station')
    return {
        name: [start, tip]
        if name == 'direct'
        else [start, point((tip[0], 0, start[2])), tip]
        for name, tip in points.items()
    }


def strip(case: str, probe: F) -> dict:
    """Enclose a supplied centerline's depth and half-depth width, independently of any graph."""
    model = fixture(case, probe)
    levels = (0, *LEVELS[case])
    step = max(b - a for a, b in zip(levels, levels[1:])) * H
    top = levels[-1] * H
    radius = H / 2 + probe
    nearest_x = 3 * H / 8
    # Every x on the strip has a floor site at this abscissa or closer.
    depth = (top - radius, top - _sqrt(radius**2 - nearest_x**2, 96).lower)
    width = (
        4 * H - 2 * radius,
        4 * H - 2 * _sqrt(radius**2 - nearest_x**2 - (step / 2) ** 2, 96).lower,
    )
    # All first contacts must be below the roof, and both bank rays
    # must start free even where depth changes between two abscissas.
    half = 7 * H / 4
    if (H / 2) ** 2 + (step / 2) ** 2 >= radius**2 or width[1] >= 2 * half:
        raise ArithmeticError('Wall covering radius or length condition failed')
    lo, hi = top - depth[1] / 2, top - depth[0] / 2
    if lo <= radius or (case == 'slot' and top - hi <= radius):
        raise ArithmeticError('Floor or lip could interrupt the width comparison')
    if (
        _squared_distance(model, point((-half, 0, lo)), point((half, 0, hi)))
        <= radius**2
    ):
        raise ArithmeticError('Half-depth station is obstructed')
    result = dict(
        depth_nm=list(map(str, depth)),
        width_nm=list(map(str, width)),
        length_nm=str(2 * half),
    )
    if case == 'boundary' and probe == PROBES[0]:
        z = top - depth[0] / 2
        required = {point((0, 0, 0)), point((0, 2 * H, z)), point((0, -2 * H, z))}
        if depth[0] != width[0] or not required.issubset(
            {a.center for a in model.atoms}
        ):
            raise ArithmeticError('The specified equality does not hold at the middle')
        result['center_tie_nm'] = str(depth[0])
    if case in ('deep', 'slot'):
        box = Box(
            point((-3 * H / 2, -H / 2, 3 * H / 2)), point((3 * H / 2, H / 2, 7 * H / 2))
        )
        if _squared_distance(model, box.lower, box.upper) <= (H / 2 + max(PROBES)) ** 2:
            raise ArithmeticError('The common interior fails at the largest radius')
        result['persistent_nm3'] = str(volume(box))
    return result
