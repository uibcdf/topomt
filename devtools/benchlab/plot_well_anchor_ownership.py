"""Show the upper axial interval next to its measured three-dimensional volume."""

import argparse
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from devtools.benchlab import well_anchor_reference as ref
from devtools.benchlab import well_collar as wells
from devtools.benchlab.well_anchor_ownership import receipt

INK = '#163048'
FREE = '#137b77'
BLOCKED = '#b94123'
BASE = '#d7e1e7'


def upper_rows(
    case: str,
) -> list[tuple[F, tuple[float, float] | None, str | None, float]]:
    """Pair the geometric axial interval with the selected public volume in Å³."""
    selected = receipt(case)['selections']['upper_void']
    h = wells.H
    rows = []
    for cut in selected['cuts']:
        r = F(cut['probe_nm'])
        interval = None
        fid = None
        if ref.upper_survives(case, r):
            low = float(h) + sqrt((r + wells.RADIUS) ** 2 - h**2)
            high = float(2 * h) - sqrt((r + ref._roof(case)) ** 2 - h**2)
            interval = 10 * low, 10 * high
            (part,) = cut['components']
            fid = part['feature_id']
        elif cut['components']:
            raise ArithmeticError('Surviving selection beyond the geometric limit')
        volume = float(500 * sum(map(F, cut['volume_nm3']['enclosed'])))
        rows.append((10 * r, interval, fid, volume))
    return rows


def draw() -> Figure:
    """Compare both wells at the same probe radii and axial scale."""
    fig = Figure(figsize=(11.7, 5.6), facecolor='white')
    axes = fig.subplots(1, 2)
    fig.subplots_adjust(left=0.125, right=0.978, bottom=0.235, top=0.715, wspace=0.14)
    fig.text(
        0.032,
        0.91,
        'Where can the probe center still fit?',
        size=18,
        color=INK,
        weight='bold',
    )
    fig.text(
        0.033,
        0.842,
        'Upper void selected at 1.328125 Å    /    Both wells share the same height scale',
        size=11,
        color=INK,
    )
    fig.text(0.033, 0.749, 'Probe (Å)', size=10, color=INK, weight='bold')
    for i, (ax, case) in enumerate(zip(axes, wells.CASES, strict=True)):
        ax.set(
            xlim=(3, 5.22),
            ylim=(-0.5, 3.5),
            yticks=[],
            xticks=[3, 3.25, 3.5, 3.75, 4, 4.25, 4.5],
        )
        ax.set_title(
            ('Uniform well', 'Collared well')[i],
            loc='left',
            color=INK,
            size=13,
            weight='bold',
            pad=11,
        )
        ax.text(4.60, 3.74, 'ID  /  Å³', size=10, color=INK, weight='bold')
        rows = upper_rows(case)
        for z in (3.25, 3.5, 4, 4.25):
            ax.vlines(z, -0.3, 3.3, color='#ecf1f4', lw=1, zorder=0)
        for name in ('displaced', 'upper'):
            z = float(10 * ref.ANCHORS[name][2])
            ax.vlines(z, -0.27, 3.27, color='#728da3', lw=1, ls='--', zorder=1)
        ax.text(3.54, 3.28, 'B', ha='center', size=10, color=INK, weight='bold')
        ax.text(3.806, 3.28, 'A', ha='center', size=10, color=INK, weight='bold')
        for j, (r, span, fid, volume) in enumerate(rows):
            y = 3 - j
            if i == 0:
                ax.text(
                    2.91,
                    y,
                    f'{float(r):.6f}'.rstrip('0'),
                    ha='right',
                    va='center',
                    size=10,
                    color=INK,
                )
            ax.hlines(y, 3, 4.5, color=BASE, lw=10, zorder=2)
            if span is not None:
                ax.hlines(y, *span, color=FREE, lw=10, zorder=3)
            for name in ('displaced', 'upper'):
                z = float(10 * ref.ANCHORS[name][2])
                if span is not None and span[0] < z < span[1]:
                    ax.plot(z, y, 'o', color='white', mec=INK, mew=1.3, ms=6, zorder=4)
                else:
                    ax.plot(z, y, 'x', color=BLOCKED, mew=2, ms=7, zorder=4)
            ax.text(4.60, y + 0.09, fid or 'Absent', size=10, color=INK, weight='bold')
            ax.text(4.60, y - 0.24, f'{volume:.6f}' if fid else '0', size=10, color=INK)
        ax.tick_params(axis='x', length=0, labelsize=9, colors=INK)
        ax.spines[:].set_visible(False)
        ax.text(3.75, -1.09, 'Height on the axis (Å)', ha='center', size=10, color=INK)
    handles = [
        Line2D([], [], color=FREE, lw=6, label='Free axial interval'),
        Line2D(
            [], [], marker='o', ls='', color='white', mec=INK, mew=1.3, label='Fits'
        ),
        Line2D([], [], marker='x', ls='', color=BLOCKED, mew=2, label='Excluded'),
    ]
    fig.legend(
        handles=handles,
        loc='lower left',
        bbox_to_anchor=(0.02, 0.015),
        ncols=3,
        columnspacing=1,
        handlelength=1.3,
        frameon=False,
        fontsize=10,
        labelcolor=INK,
    )
    fig.text(
        0.501,
        0.050,
        'A   Midpoint, 3.75 Å       B   Displaced, 3.59375 Å',
        color=INK,
        size=10,
        weight='bold',
    )
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    draw().savefig(args.output, dpi=150)
