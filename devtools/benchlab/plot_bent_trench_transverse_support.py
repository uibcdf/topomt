"""Show the clipped cleft section and its independently clear reference slice."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_transverse_support as support
from devtools.benchlab import bent_trench_width as trench


def plot(source: Path, output: Path) -> None:
    """Draw one recorded refined section in cross-sectional coordinates."""
    with gzip.open(source, 'rt') as stream:
        data = json.load(stream)
    if data['chain_sha256'] != support.RECEIPTS['refined']:
        raise ValueError('Expected the refined transverse-support record')
    row = data['support']['cleft']['layouts']['three'][1]['sections'][0]
    x, _, _ = map(F, row['station_nm'])
    model = trench.fixture()
    _, check, _, _ = sections._inputs()
    core = check['reference']['cores']['cleft']
    _, lo_y, lo_z = (10 * float(F(v)) for v in core['lower_nm'])
    _, hi_y, hi_z = (10 * float(F(v)) for v in core['upper_nm'])
    border = 10 * float(F(check['bands_nm'][1][0]))
    y_lim, z_lim = (-5, 5), (0, 10)
    y, z = np.meshgrid(np.linspace(*y_lim, 512), np.linspace(*z_lim, 500))
    radius = float((model.atoms[0].radius + model.probe) * 10)
    blocked = np.zeros_like(y, dtype=bool)
    for atom in model.atoms:
        dx = float((atom.center[0] - x) * 10)
        if abs(dx) <= radius:
            ay, az = (float(v * 10) for v in atom.center[1:])
            blocked |= dx**2 + (y - ay) ** 2 + (z - az) ** 2 <= radius**2
    fig, ax = plt.subplots(figsize=(6.1, 5.3), layout='constrained')
    ax.contourf(y, z, blocked, levels=[0.5, 1.5], colors=['#dce1e8'])
    ax.add_patch(
        Rectangle(
            (lo_y, lo_z),
            hi_y - lo_y,
            hi_z - lo_z,
            fill=False,
            edgecolor='#53647d',
            linewidth=1.3,
        )
    )
    ax.add_patch(
        Rectangle(
            (border, lo_z),
            hi_y - border,
            hi_z - lo_z,
            facecolor='#e5c1d4',
            edgecolor='#903b68',
            linewidth=0.9,
            hatch='///',
        )
    )
    ax.axvline(border, linestyle='--', color='#6b7384', linewidth=1)
    for witness in row['parts'].values():
        _, wy, wz = (float(F(v) * 10) for v in witness)
        ax.plot(wy, wz, marker='o', mfc='white', mec='#334056', ms=5)
    _, sy, sz = (float(F(v) * 10) for v in row['station_nm'])
    ax.plot(sy, sz, 'o', color='#127c70', ms=6.5)
    ax.set(
        xlim=y_lim,
        ylim=z_lim,
        aspect='equal',
        xlabel='y across the arm (Å)',
        ylabel='z above the floor (Å)',
        title=f'Cleft section at x = {float(x * 10):.2f} Å',
    )
    fig.legend(
        handles=[
            Patch(
                facecolor='#e5c1d4',
                edgecolor='#903b68',
                label='Previously omitted slice',
            ),
            Line2D(
                [0],
                [0],
                color='#127c70',
                marker='o',
                linestyle='none',
                label='Course station',
            ),
            Line2D(
                [0],
                [0],
                marker='o',
                mfc='white',
                mec='#334056',
                linestyle='none',
                label='Part witness',
            ),
        ],
        loc='outside lower center',
        frameon=False,
        ncol=3,
    )
    fig.savefig(output, dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    plot(args.source, args.output)
