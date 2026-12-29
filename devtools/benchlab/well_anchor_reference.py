"""Certify the missing probe cuts and the upper slab limit in two lattice wells."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab import well_collar as wells
from devtools.benchlab import well_volume_partition as balance
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.volume_request import VolumeRequest

PROTOCOL = '23829f3df139f80045e96d5158cb3b5f487b546d0542d173410d81ed580d57b0'
DIGESTS = {
    'uniform': '9cf3e5fbe95791e2ca1c4662eaaa8d74ebf4f3d4da90cd8734fd8a969507b947',
    'collar': '35459ef1be20f543e6bdc03b23ba5d1ec6f914bc01d18c688b3d60fda12d852f',
}
EXTRA = F(9, 64)
PROBES = tuple(sorted(set(wells.PROBES) | set(balance.PROBES) | {EXTRA}))
ANCHORS = dict(balance.ANCHORS, displaced=point((0, 0, F(23, 64))))
SUPPLEMENT = tuple(r for r in PROBES if r not in balance.PROBES)


def _roof(case: str) -> F:
    if case not in wells.CASES:
        raise ValueError('Unknown well geometry')
    return wells.COLLAR_RADIUS if case == 'collar' else wells.RADIUS


def upper_limit(case: str) -> tuple[F, F]:
    """Bound the contact radius where the two sheets cover the upper slab in nm."""
    h, a = wells.H, wells.RADIUS
    delta = _roof(case) - a
    # At contact the two covered thicknesses sum to h. The difference
    # of their squares is 2 * delta * the mean expanded radius.
    mean2 = (5 * h**2 - delta**2) / (4 * (1 - (delta / h) ** 2))
    root = _sqrt(mean2, 96)
    return root.lower - a - delta / 2, root.upper - a - delta / 2


def upper_survives(case: str, probe: F) -> bool:
    """Test whether any upper-slab center survives after splitting at the middle plane."""
    if not wells.BARE_CONTACT <= probe <= wells.FULL:
        raise ValueError('Use the closed layers in the declared radius range')
    h = wells.H
    bottom = (probe + wells.RADIUS) ** 2 - h**2
    top = (probe + _roof(case)) ** 2 - h**2
    # Beyond the vacant roof tile an ordinary atom is within h/sqrt(2)
    # horizontally. Check it also covers the larger cardinal thickness.
    if top + h**2 / 2 > (probe + wells.RADIUS) ** 2:
        raise ArithmeticError('The complete tiles do not support the layer proof')
    # sqrt(bottom) + sqrt(top) < h with contact excluded.
    gap = h**2 - bottom - top
    return gap > 0 and gap**2 > 4 * bottom * top


def inventory(case: str, probe: F) -> tuple[int, int]:
    """Return the predicted region and opening counts on the reserved cuts."""
    if probe not in PROBES:
        raise ValueError('Use a reserved probe')
    if probe < wells.BARE_CONTACT:
        return 1, int(probe < wells.H - _roof(case))
    return int(upper_survives('uniform', probe)) + int(upper_survives(case, probe)), 0


def check_cut(case: str, probe: F, row: dict) -> None:
    """Check the finite inventory and all four positions against the construction."""
    if (row['regions'], row['openings']) != inventory(case, probe):
        raise ArithmeticError('Unexpected reference inventory')
    model = replace(wells.fixture(case), probe=probe)
    if model.digest != row['model_sha256']:
        raise ArithmeticError('A different atomic model supplied the reference')
    owners: dict[str, str] = {}
    for name, xyz in ANCHORS.items():
        expected = wells.anchor_reference(model, case, xyz)
        loc = row['locations'][name]
        label = loc['region']
        if (expected['fit'] == 'free') != loc['free'] or (label is not None) != loc[
            'free'
        ]:
            raise ArithmeticError('The finite reference disagrees with an axial fit')
        if label is not None:
            if bool(row['incidence'][label]) != (expected['access'] == 'open'):
                raise ArithmeticError('The reference assigns a different exit')
            slab = (
                'lower' if probe < wells.BARE_CONTACT or xyz[2] < wells.H else 'upper'
            )
            if owners.setdefault(slab, label) != label:
                raise ArithmeticError('Points in the same slab have separate owners')
    if len(owners) != row['regions'] or set(owners.values()) != set(row['incidence']):
        raise ArithmeticError('The markers do not account for every expected component')


def supplement(case: str) -> dict:
    """Verify the two closure samples and the displaced-point control independently."""
    if (
        sha256((wells.CASE / 'anchor_ownership_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('Changed well ownership protocol')
    model = wells.fixture(case)
    result = {}
    for probe in SUPPLEMENT:
        row, _ = _measure_with_context(
            replace(model, probe=probe),
            ANCHORS,
            VolumeRequest(absolute_nm3=F(1, 10**9)),
        )
        check_cut(case, probe, row)
        result[str(probe)] = row
        print(case, probe, row['regions'], row['openings'], flush=True)
    return dict(
        schema='topomt.benchlab.well-anchor-reference/1',
        protocol_sha256=PROTOCOL,
        case=case,
        upper_limit_nm=list(map(str, upper_limit(case))),
        reference=result,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=wells.CASES)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, supplement(args.case))
