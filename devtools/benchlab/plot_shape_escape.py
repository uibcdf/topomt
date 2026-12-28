"""Compare the center-line fit bound with the full stepped-floor inventory."""

import argparse
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from devtools.benchlab import shape_escape_reference as ref
from devtools.benchlab import shape_escape_replay as replay
from devtools.benchlab.asymmetric_chamber import _read

INK = '#17354b'
OPEN = '#00675d'
ENCLOSED = '#aa4017'


def draw() -> Figure:
    """Place the exact periodic profile next to the seven measured witnesses."""
    source = _read(
        ref.ROOT / 'shape_escape_stepped_floor_v1.json.gz',
        replay.REPLAYS['stepped_floor'],
    )
    (cut,) = [c for c in source['cuts'] if F(c['probe_nm']) == F(0.4625)]
    centers = np.array(
        [[float(10 * F(x)) for x in v['center_nm']] for v in cut['voids'].values()]
    )
    pitch = float(ref.P * 10)
    x = np.linspace(0, 4 * pitch, 1025)
    offset = x - pitch * np.round(x / pitch)
    fit = np.sqrt(float(100 * (4 * ref.P**2 + ref.D**2)) + offset**2) - float(
        10 * ref.R
    )
    gate = 10 * (sqrt(ref.GATE2) - float(ref.R))
    fig = Figure(figsize=(11.2, 4.2), layout='constrained')
    profile, section = fig.subplots(1, 2)
    for ax, heading in (
        (profile, 'Where can a probe fit and stay enclosed?'),
        (section, 'Seven voids remain at 4.625 Å'),
    ):
        ax.set_title(heading, loc='left', color=INK, weight='bold', pad=15)
        ax.set_xlabel('Position along x (Å)', color=INK, labelpad=8)
        ticks = np.arange(5) * pitch
        ax.set_xticks(ticks, [f'{v:g}' for v in ticks])
        ax.set_xlim(-0.12, 4 * pitch + 0.12)
        ax.tick_params(colors=INK, length=0, pad=5)
        ax.spines[:].set_visible(False)
        ax.grid(axis='y', color='#d9e2e8', linewidth=0.8)
        ax.set_axisbelow(True)
    profile.set_ylabel('Probe radius (Å)', color=INK)
    profile.set_ylim(4.385, 4.643)
    profile.plot(x, fit, color=INK, lw=2, label='Fit limit on the line')
    profile.axhline(gate, color=OPEN, lw=1.6, ls='--', label='Hull limit')
    profile.fill_between(
        x,
        gate,
        fit,
        where=fit > gate,
        interpolate=True,
        color=ENCLOSED,
        label='Enclosed',
    )
    profile.axhline(4.625, color=ENCLOSED, linestyle=':', lw=1.7)
    profile.text(6.25, 4.629, '4.625 Å', ha='center', color=ENCLOSED)
    profile.legend(
        loc='upper center',
        bbox_to_anchor=(0.5, -0.22),
        frameon=False,
        ncol=3,
        fontsize=9,
        labelcolor=INK,
        columnspacing=1.2,
    )
    section.set_ylabel('Height at y = 0 (Å)', color=INK)
    section.set_ylim(10.1, 15.95)
    section.set_yticks([11, 12, 13, 14, 15])
    level = float(10 * (ref.H - ref.D))
    section.plot([0, 4 * pitch], [level, level], color=INK, linestyle='--')
    section.text(
        6.25, level + 0.23, 'Original line at 14.925 Å', color=INK, ha='center'
    )
    section.scatter(
        centers[:, 0],
        centers[:, 2],
        s=85,
        color=ENCLOSED,
        label='One position in each closed component',
    )
    section.legend(
        loc='upper center',
        bbox_to_anchor=(0.5, -0.22),
        frameon=False,
        fontsize=9,
        labelcolor=INK,
    )
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    draw().savefig(args.output, dpi=144)
