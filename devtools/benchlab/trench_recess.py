"""Reserved terminal, lateral and paired recesses on one exposed trench."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path

from devtools.reference_validator.model import Atom, Box, Model, point

PITCH = F(1, 4)
PROBES = tuple(PITCH * q for q in (F(3, 8), F(7, 16), F(1, 2), F(17, 32)))
PROTOCOL = '2704a4903ddfe09d7420a741ba0d8f7ae5082b6e65c0fcc6e4fa8c6497ba7e10'
BOUNDS = {
    'terminal': ((-4, -2, -3), (7, 2, 0)),
    'lateral': ((-4, -2, -3), (4, 5, 0)),
    'larger_terminal': ((-4, -2, -4), (8, 2, 0)),
    'paired': ((-7, -2, -3), (7, 2, 0)),
}


def _nm(xyz):
    return point([v * PITCH for v in xyz])


def _vacancies(case):
    lost = set(product(range(-3, 4), range(-1, 2), (-1, 0)))
    if case == 'larger_terminal':
        lost.add((4, 0, -1))
        lost.update(product(range(5, 8), range(-1, 2), range(-3, 0)))
        return lost
    branch = {(4, 0, -1), *product((5, 6), range(-1, 2), (-2, -1))}
    # A rigid translation and quarter turn of the same missing block
    # attaches it to the long bank instead of the far end.
    if case == 'lateral':
        lost.update((-y, x - 2, z) for x, y, z in branch)
    else:
        lost.update(branch)
        if case == 'paired':
            lost.update((-x, y, z) for x, y, z in branch)
    return lost


def fixture(case: str, probe: F) -> Model:
    """Build the specified strict model in nm with atom indices in lattice order."""
    if case not in BOUNDS or probe not in PROBES:
        raise ValueError('Use a reserved construction and probe radius')
    protocol = (
        Path(__file__).resolve().parents[2]
        / 'devguide/DFND/trench_and_recess_controls.md'
    )
    if sha256(protocol.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('The reserved trench protocol changed')
    lo, hi = BOUNDS[case]
    grid = product(*(range(a, b + 1) for a, b in zip(lo, hi, strict=True)))
    holes = _vacancies(case)
    retained = (site for site in grid if site not in holes)
    atoms = tuple(Atom(i, _nm(site), PITCH / 2) for i, site in enumerate(retained))
    return Model(atoms, probe, Box(_nm(lo), _nm(hi)), PROTOCOL)


def approaches(case: str) -> list[list[tuple[F, F, F]]]:
    """Provide fixed routes through the central vacancy to each block center."""
    if case not in BOUNDS:
        raise ValueError('Unknown trench')
    neck, end, depth = {
        'terminal': (4, F(11, 2), F(3, 2)),
        'lateral': (2, F(7, 2), F(3, 2)),
        'larger_terminal': (4, F(6), F(2)),
        'paired': (4, F(11, 2), F(3, 2)),
    }[case]
    paths = []
    directions = [(0, 1)] if case == 'lateral' else [(1, 0)]
    if case == 'paired':
        directions.append((-1, 0))
    for x, y in directions:
        paths.append(
            [
                _nm((0, 0, -F(1, 2))),
                _nm((0, 0, -1)),
                _nm((x * neck, y * neck, -1)),
                _nm((x * end, y * end, -1)),
                _nm((x * end, y * end, -depth)),
            ]
        )
    return paths
