"""Draw the known bend and the sampled depth-to-width comparison."""

import argparse
import gzip
import json
from fractions import Fraction as F
from io import BytesIO
from itertools import product
from pathlib import Path

from matplotlib import rc_context
from matplotlib.figure import Figure

from devtools.benchlab.curved_depressions import AXES, COURSE, PITCH, PROBES, fixture


def _plot(receipt: Path, output: Path) -> None:
    with gzip.open(receipt, 'rt') as stream:
        data = json.load(stream)
    if data['schema'] != 'topomt.benchlab.curved-depressions/1':
        raise ValueError('Unexpected bend study')
    cut = next(row for row in data['cuts'] if F(row['probe_nm']) == PROBES[0])
    shallow = fixture('shallow')
    roof = {atom.center[:2] for atom in shallow.atoms if atom.center[2] == 5 * PITCH}
    carved = [
        (float(i * PITCH * 10), float(j * PITCH * 10))
        for i, j in product(*AXES[:2])
        if (i * PITCH, j * PITCH) not in roof
    ]
    figure = Figure(figsize=(9.0, 4.2), layout='constrained')
    plan, depth = figure.subplots(ncols=2)
    plan.scatter(
        *zip(*carved, strict=True),
        marker='s',
        color='#cbd9e3',
        label='Carved lattice sites',
    )
    xs, ys = zip(*[(10 * float(x), 10 * float(y)) for x, y in COURSE], strict=True)
    plan.plot(
        (xs[0], xs[-1]),
        (ys[0], ys[-1]),
        '--',
        color='#ab4c27',
        label='Blocked straight chord',
    )
    plan.plot(xs, ys, color='#007766', lw=2.1, label='Open course')
    stations = cut['models']['shallow']['reference']['sections']
    for number, row in enumerate(stations, start=1):
        x, y, _ = map(F, row['roof_nm'])
        dx, dy, _ = map(F, row['normal'])
        lo, hi = [F(wall['distance_nm'][0]) for wall in row['opposing_walls']]
        ends = ((x - dx * lo, y - dy * lo), (x + dx * hi, y + dy * hi))
        plan.plot(
            *zip(*[(10 * float(u), 10 * float(v)) for u, v in ends], strict=True),
            color='#263d50',
            lw=1,
        )
        plan.annotate(
            str(number),
            (float(x * 10), float(y * 10)),
            xytext=(5, 4),
            textcoords='offset points',
            fontweight='bold',
        )
    plan.set(
        xlabel='x (Å)',
        ylabel='y (Å)',
        aspect='equal',
        title='Plan shared by both models',
        ylim=(-13, 22),
    )
    plan.legend(loc='upper left', frameon=False, fontsize='small')

    for case, label, color, marker in (
        ('shallow', 'Shallow groove', '#007766', 'o'),
        ('deep', 'Deep depression', '#ab4c27', 'D'),
    ):
        rows = cut['models'][case]['reference']['sections']
        values = [float(sum(map(F, row['depth_over_width'])) / 2) for row in rows]
        depth.scatter(
            range(1, 4), values, s=47, color=color, marker=marker, label=label
        )
    depth.set(
        xlabel='Section on plan',
        ylabel='Vertical depth / horizontal width',
        xticks=(1, 2, 3),
        ylim=(0, 2.65),
        xlim=(0.6, 3.4),
        title='Local sections at 1.4 Å probe radius',
    )
    depth.set_axisbelow(True)
    depth.grid(axis='y', alpha=0.23)
    depth.spines[['top', 'right']].set_visible(False)
    depth.legend(loc='center right', frameon=False, fontsize='small')

    svg = BytesIO()
    with rc_context({'svg.hashsalt': 'topomt-curved-depressions/1'}):
        figure.savefig(svg, format='svg', metadata={'Date': None})
    output.write_bytes(
        b'\n'.join(line.rstrip() for line in svg.getvalue().splitlines()) + b'\n'
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('receipt', type=Path)
    parser.add_argument('output', type=Path)
    arguments = parser.parse_args()
    _plot(arguments.receipt, arguments.output)
