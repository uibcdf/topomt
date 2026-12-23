"""Plot the inferred planar path and compare its transverse directions."""

import argparse
import gzip
import json
from fractions import Fraction as F
from io import BytesIO
from pathlib import Path

from matplotlib import rc_context
from matplotlib.figure import Figure

from devtools.benchlab.curved_depressions import COURSE, PROBES


def _xy(rows):
    return zip(*[(10 * float(x), 10 * float(y)) for x, y, *_ in rows], strict=True)


def _plot(receipt, output):
    with gzip.open(receipt, 'rt') as stream:
        data = json.load(stream)
    if data['schema'] != 'topomt.benchlab.inferred-mouth-frame/1':
        raise ValueError('Unexpected local-frame study')
    cuts = data['models']['shallow']['cuts']
    frame = cuts[str(PROBES[0])]['frame']
    figure = Figure(figsize=(8.9, 4.05), layout='constrained')
    plan, error = figure.subplots(ncols=2)
    plan.plot(*_xy(COURSE), '--', color='#b54b19', lw=1.7, label='Construction course')
    plan.plot(
        *_xy([list(map(F, p)) for p in frame['path_nm']]),
        color='#007766',
        lw=2.2,
        label='Inferred path',
    )
    for i, row in enumerate(frame['sections'], 1):
        if row['status'] != 'accepted':
            continue
        position = list(map(F, row['roof_nm']))
        normal = list(map(F, row['normal']))
        lo, hi = [F(w['distance_nm'][0]) for w in row['opposing_walls']]
        targets = [
            [x + w * n for x, n in zip(position, normal, strict=True)]
            for w in (-lo, hi)
        ]
        plan.plot(*_xy(targets), color='#263d50', lw=1)
        plan.annotate(
            str(i),
            (10 * float(position[0]), 10 * float(position[1])),
            xytext=(5, 4),
            textcoords='offset points',
            fontweight='bold',
        )
    plan.set(
        xlabel='x (Å)',
        ylabel='y (Å)',
        aspect='equal',
        title='Path and inferred transverse sections',
        ylim=(-14, 22),
    )
    plan.legend(loc='upper left', frameon=False, fontsize='small')
    for radius, marker, color in zip(
        PROBES, ('o', 'D'), ('#007766', '#b54b19'), strict=True
    ):
        errors = [
            row['transverse_error_deg'] for row in cuts[str(radius)]['comparison']
        ]
        offset = -0.045 if marker == 'o' else 0.045
        error.scatter(
            [n + offset for n in (1, 2, 3)],
            errors,
            s=50,
            marker=marker,
            color=color,
            label=f'{10 * float(radius):.1f} Å probe',
        )
    error.axhline(20, lw=1, ls=':', c='#667788', label='Trial tolerance')
    error.set(
        xlabel='Section on plan',
        ylabel='Angle to construction normal (degrees)',
        xticks=(1, 2, 3),
        ylim=(-0.7, 22),
        xlim=(0.65, 3.35),
        title='Measured direction error',
    )
    error.legend(loc='center right', frameon=False, fontsize='small')
    error.set_axisbelow(True)
    error.grid(axis='y', alpha=0.21)
    error.spines[['top', 'right']].set_visible(False)
    svg = BytesIO()
    with rc_context({'svg.hashsalt': 'topomt-inferred-mouth-frame/1'}):
        figure.savefig(svg, format='svg', metadata={'Date': None})
    output.write_bytes(
        b'\n'.join(line.rstrip() for line in svg.getvalue().splitlines()) + b'\n'
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('receipt', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _plot(args.receipt, args.output)
