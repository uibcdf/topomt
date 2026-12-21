"""Replay the accepted three-mouth proposals through the public evaluator."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_decision_study import THREE, TURNS, _frame, _load
from topomt import pyunitwizard as puw

PANEL = '3f461fe9a32b8c5463c276cbc72cd9d16e89eb7ffe82a01288cc1b12283c5926'
PANEL_PATH = 'branched_tube_y/junction_decision_v1.json.gz'


def captured_proposal(case: str) -> tuple:
    """Load the frozen inputs and independent outcome for a public replay."""
    saved = _load((PANEL_PATH, PANEL))['results'][case]
    (selected,) = saved['decision']['positions'].values()
    if saved['decision']['method'] == 'wall':
        report = saved['wall_report']
    else:
        report = _load(TURNS[case])['results']['partitions']['report']
    alternatives = {
        name: [
            (
                puw.quantity(list(map(F, s['position_nm'])), 'nm'),
                tuple(map(F, s['normal'])),
            )
            for s in report['sections'][name]
        ]
        for name in selected['extent']['candidates']
    }
    center = puw.quantity(list(map(F, selected['center_nm'])), 'nm')
    return center, alternatives, saved, selected['extent']


def replay(case: str, backend: str) -> dict:
    """Evaluate one frozen spatial proposal without a validator in the public path."""
    topo, _, _ = _frame(case, backend)
    (channel,) = topo.get_features(by='type', value='channel')
    center, alternatives, saved, expected = captured_proposal(case)
    report = topo.evaluate_feature_junction(
        channel.feature_id, center, alternatives, include_volumes=True
    )
    if (
        report['status'] != 'supported'
        or report['result_key'] != saved['result_key']
        or len(report['extents']) != len(expected['extents'])
        or len(report['common_extent_groups']) != 1
        or {
            label
            for label, row in report['alternatives'].items()
            if row['status'] == 'admitted'
        }
        != set(alternatives)
    ):
        raise ArithmeticError(f'{case} failed the declared junction readback')
    volumes = {}
    for name, quantity in report['volume_intervals'].items():
        lo, hi = map(F, (puw.get_value(q, to_unit='nm**3') for q in quantity))
        ref_lo, ref_hi = map(F, expected['volumes'][name])
        if max(lo, ref_lo) > min(hi, ref_hi):
            raise ArithmeticError(
                f'{case} public and independent {name} bounds disagree'
            )
        volumes[name] = list(map(str, (lo, hi)))
    return dict(
        case=case,
        result_key=report['result_key'],
        mesh_key=report['mesh_key'],
        center_nm=report['center_nm'],
        original_openings=sorted(report['openings']),
        extents=report['extent_status'],
        admitted_count=len(report['extents']),
        common_extent_groups=report['common_extent_groups'],
        volume_intervals_nm3=volumes,
    )


def main():
    """Write the public replay receipt for one registered capture."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', choices=THREE)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    result = replay(args.case, args.backend)
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.public-junction-evaluation/1',
            panel_sha256=PANEL,
            result=result,
        ),
    )


if __name__ == '__main__':
    main()
