"""Certify fit and the widest escape along straight parts of two saved courses."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise, product
from pathlib import Path

from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.folded_course_transfer import ROOT
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _sqrt
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import _squared

PROTOCOLS = {
    'shape_and_escape_protocol.md': 'fae9b19af01e99e677f03d41895f44d3c38fbc26c4f4717eb5028737608f249d',
    'shape_separators_protocol.md': '9ac734e61f15849de5cfa237262ae1cd928ea85a28208dbcb04df0227845eee7',
}
OBSERVATIONS = '04897ddc8f550e28cd94512e9bc488184e2c7790e7964e20e75fd31081036516'
P = F(5, 16)
R = F(0.188)
BASE = F(0.14)
D = BASE / 2
H = 5 * P
GATE2 = 4 * P**2 + (P / 2) ** 2
TEST = F(0.458)
RADII = (BASE, F(0.39), F(0.439), F(0.455), TEST, F(0.4625))


def _pair(interval) -> list[str]:
    return [str(interval.lower), str(interval.upper)]


def access(row: dict, radius: F) -> str:
    """Apply strict clearance at the anchor and along the best path."""
    r2 = (R + radius) ** 2
    if r2 >= F(row['fit2']):
        return 'excluded'
    return 'open' if r2 < F(row['escape2']) else 'enclosed'


def _strip(model: Model, shallow: bool) -> tuple[F, F]:
    """Prove the fit and path bounds between every pair of half-cell endpoints."""
    y = D if shallow else F(0)
    a = point((0, y, H - D))
    up = point((0, y, H))
    end = point((0, 0, H))
    width = 2 * P - y
    fit2, vertical2 = width**2 + D**2, width**2
    for site in {atom.center for atom in model.atoms}:
        x, v, w = site
        yz = point((0, v, w))
        # Subtract squared distance to the nearest lattice abscissa.
        # The remainder is affine in x on each half-cell. The transverse
        # movement is identical at every x, so only its minimum enters.
        ends = range(-8, 0) if shallow else range(9)
        margin = min((k * P / 2 - x) ** 2 - (k % 2 * P / 2) ** 2 for k in ends)
        if (
            margin + _squared(yz, a) < fit2
            or margin + _squared(yz, _closest(yz, a, up)) < vertical2
            or (shallow and margin + _squared(yz, _closest(yz, a, end)) < fit2)
        ):
            raise ValueError('An atom violates the continuous strip clearance')
    # At every abscissa the upper bank on the nearest column attains
    # both pointwise upper bounds, at the anchor and at the vertical exit.
    return fit2, vertical2


def _banks(model: Model) -> None:
    """Require a full exterior cover and the three intervening bank planes."""
    box = Box(point((-7 * P, -4 * P, 0)), point((7 * P, 4 * P, H)))
    if (
        model.domain != box
        or model.probe != BASE
        or any(atom.radius != R for atom in model.atoms)
    ):
        raise ValueError('Unexpected domain or atom and probe radii')
    # The bottom and both end walls have a full grid. On the top and
    # every x-column the nearest bank is at most 2P away in y.
    required = {
        (i * P, j * P, k * P)
        for i, j, k in product(range(-7, 8), range(-4, 5), range(6))
        if k == 0 or abs(i) == 7 or abs(j) >= 2
    }
    if not required.issubset(a.center for a in model.atoms):
        raise ValueError('Missing bank, hull or separator site')


def certify(model: Model, *, shallow: bool = False) -> tuple[F, F]:
    """Check the full banks and the strip's lower and upper clearance limits."""
    _banks(model)
    return _strip(model, shallow)


def void_centers(model: Model, radius: F) -> list[tuple[F, F, F]]:
    """Count all free components using the column proof in shape_voids_protocol."""
    _banks(model)
    if radius < TEST:
        raise ValueError('This proof requires a radius of at least 4.58 angstroms')
    q = (radius + R) / P
    reach2 = F(9, 2) - q * q
    if reach2 <= 0:
        return []
    if _sqrt(F(5, 2), 96).upper + _sqrt(reach2, 96).upper >= q:
        raise ArithmeticError('Insufficient clearance margin for blocked columns')
    lattice = [tuple(v / P for v in a.center) for a in model.atoms]
    if any(v.denominator != 1 for c in lattice for v in c):
        raise ValueError('Expected the original lattice')
    sites = [(2 * int(x), 2 * int(y), 2 * int(z)) for x, y, z in lattice]
    centers = []
    for i, k in product(range(-7, 7), range(5)):
        # Doubled coordinates retain exact squared distances in quarter units.
        a, b = 2 * i + 1, 2 * k + 1
        nearest = min((a - x) ** 2 + y * y + (b - z) ** 2 for x, y, z in sites)
        if nearest == 18:
            centers.append(point((a * P / 2, 0, b * P / 2)))
        elif nearest > 10:
            raise ArithmeticError('Unexpected center clearance')
    return centers


def _support(row: dict, y: F, lo: F, hi: F) -> list[dict]:
    """Intersect the strip with the saved course in travel order, including gaps."""
    cursor = lo
    result = []
    for obs in row['observations']:
        key = obs['location']['route']
        route = row['routes'][key]['route_nm']
        start = cursor
        for a, b in pairwise([tuple(map(F, p)) for p in route]):
            left, right = max(a[0], lo), min(b[0], hi)
            if right <= left:
                continue
            if left != cursor or a[1:] != b[1:] or a[1:] != (y, H - D):
                raise ValueError('The strip does not follow the original course')
            cursor = right
        if cursor > start:
            result.append(
                dict(route=key, x_nm=[str(start), str(cursor)], shape=obs['shape'])
            )
    if cursor != hi:
        raise ValueError('Incomplete strip in the saved course')
    return result


def _length(threshold2: F) -> list[str]:
    """Bound the measure of the strict periodic inequality on four full cells."""
    if not 0 < threshold2 < (P / 2) ** 2:
        raise ValueError('Expected a partial interval in every lattice cell')
    return _pair(_exact(4) * (_exact(P) - _exact(2) * _sqrt(threshold2, 96)))


def _record(model: Model, row: dict, shallow: bool) -> dict:
    f2, v2 = certify(model, shallow=shallow)
    y, lower, upper = (D, -4 * P, -P / 2) if shallow else (F(0), F(0), 4 * P)
    support = _support(row, y, lower, upper)
    zero = ['0', '0']
    return dict(
        support=support,
        y_nm=str(y),
        z_nm=str(H - D),
        fit_base2=str(f2),
        vertical_base2=str(v2),
        possible_length_nm=zero if shallow else _length(GATE2 - f2),
        enclosed_length_nm=zero if shallow else _length((R + TEST) ** 2 - f2),
    )


def _anchor(strip: dict, x: F) -> dict:
    y, z = F(strip['y_nm']), F(strip['z_nm'])
    (owner,) = [r for r in strip['support'] if F(r['x_nm'][0]) <= x <= F(r['x_nm'][1])]
    shift2 = (x - P * round(x / P)) ** 2
    fit2 = F(strip['fit_base2']) + shift2
    vertical2 = F(strip['vertical_base2']) + shift2
    start, up = [x, y, z], [x, y, H]
    if y:
        # The inclined exit already reaches the fit bound.
        path = [start, [x, F(0), H]]
    else:
        # Walk away from the nearest column. In this half-cell local fit
        # can only improve. The vertical path at the gap attains GATE2.
        gap = (x // P + F(1, 2)) * P
        path = [start, [gap, y, z], [gap, y, H]] if gap != x else [start, up]
    return dict(
        route=owner['route'],
        shape=owner['shape'],
        point_nm=list(map(str, start)),
        exit_nm=[list(map(str, p)) for p in path],
        fit2=str(fit2),
        vertical2=str(vertical2),
        escape2=str(min(fit2, GATE2)),
    )


def reference() -> dict:
    """Freeze all-atom predictions before any new graph is consulted."""
    for file, digest in PROTOCOLS.items():
        if sha256((ROOT / file).read_bytes()).hexdigest() != digest:
            raise ValueError('The registered predictions changed')
    observations = _read(ROOT / 'parent_shape_observations_v1.json.gz', OBSERVATIONS)
    received = {row['case']: row for row in observations['cases']}
    paths = 'support_selection_v1.json.gz'
    sources = _read(ROOT / paths, observations['source_sha256'][paths])
    if (
        received['folded_corner']['observations'][0]['width_nm'] is not None
        or received['covered_groove']['observations'][0]['location']['kind']
        != 'station'
    ):
        raise ValueError('Reassess the scope of the folded and covered controls')
    cases = {}
    for case in ('stepped_floor', 'transition'):
        model, _, _ = controls.fixture(case)
        row = received[case]
        (source,) = [r for r in sources['planar'] if r['system'] == case]
        key = row['parent_support']['context']['result_key']
        if source['model_sha256'] != model.digest or source['result_key'] != key:
            raise ValueError('Different source or support')
        center = _record(model, row, False)
        strips = dict(center=center)
        anchors = dict(column=_anchor(center, 2 * P))
        if case == 'stepped_floor':
            strips['shallow'] = _record(model, row, True)
            anchors.update(
                shallow=_anchor(strips['shallow'], -5 * P / 2),
                gap=_anchor(center, F(0)),
            )
        for i in range(4):
            x = P * (i + F(1, 2))
            name = f'mid-{i + 1}'
            anchors[name] = _anchor(center, x)
            for scale in (-15, -5, 5, 15):
                anchors[f'{name}/{scale:+}'] = _anchor(center, x + F(scale, 1000))
        cases[case] = dict(
            model_sha256=model.digest, result_key=key, strips=strips, anchors=anchors
        )
    return dict(
        schema='topomt.benchlab.shape-escape-reference/1',
        protocols=PROTOCOLS,
        observations_sha256=OBSERVATIONS,
        radius_nm=str(R),
        pitch_nm=str(P),
        gate2=str(GATE2),
        probes_nm=list(map(str, RADII)),
        cases=cases,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, reference())
