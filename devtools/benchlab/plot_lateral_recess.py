"""Plot the lateral turn and the length that admits a straight approach."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from matplotlib.figure import Figure

from devtools.benchlab.terminal_recess import receipt
from devtools.benchlab.trench_approach import direct_fraction
from devtools.benchlab.trench_recess import PROBES

INK = '#19354a'
TEAL = '#06766b'
RUST = '#ad451c'
GREY = '#d8e3e7'


def panel() -> Figure:
    """Project one turn and plot the continuous test beside the five stations."""
    fig = Figure(figsize=(10.4, 4.15))
    view, bands = fig.subplots(1, 2, gridspec_kw={'width_ratios': [1, 1.32]})
    fig.subplots_adjust(left=0.054, right=0.962, top=0.815, bottom=0.19, wspace=0.24)
    for ax in (view, bands):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, labelcolor=INK, labelsize=10)
        ax.set_yticks([])
        ax.set_xticks([-5, -2.5, 0, 2.5, 5])
        ax.set_xlim(-5.65, 5.65)
        ax.set_xlabel(
            'Position along the trench (Å)', color=INK, labelpad=9, fontsize=11
        )
    view.set_title(
        'Lateral entrance from the west',
        loc='left',
        color=INK,
        pad=16,
        fontweight='bold',
    )
    view.set_aspect('equal')
    view.set_ylim(-0.95, 7.05)
    paths = receipt(PROBES[0], case='lateral')['approaches']['lateral']
    view.plot([-5, 5], [0, 0], color=GREY, lw=7, solid_capstyle='round')
    for name, colour, style in [
        ('direct_-2', RUST, '--'),
        ('via_middle_-2', TEAL, '-'),
    ]:
        path_x, path_y, _ = zip(
            *[[float(F(v) * 10) for v in p] for p in paths[name]['points_nm']],
            strict=True,
        )
        view.plot(path_x, path_y, style, c=colour, lw=2.7, solid_capstyle='round')
    view.scatter([-5, -2.5, 0, 2.5, 5], [0] * 5, s=37, c=INK, zorder=4)
    view.scatter([0], [5], marker='D', s=64, c=TEAL, zorder=4)
    view.text(0, 5.55, 'Neck center', ha='center', va='bottom', fontsize=11, color=INK)
    view.text(
        -3.5,
        3.25,
        'Blocked',
        rotation=45,
        ha='center',
        va='center',
        fontsize=10,
        color=RUST,
    )
    view.text(0.42, 2.4, 'Clear via\nthe middle', va='center', fontsize=11, color=TEAL)
    view.text(-5, 0.94, 'West', ha='center', fontsize=10, color=INK)
    view.text(5, 0.94, 'East', ha='center', fontsize=10, color=INK)
    bands.set_title(
        'Starting points with a clear straight route',
        loc='left',
        color=INK,
        pad=16,
        fontweight='bold',
    )
    bands.set_ylim(-0.5, 2.79)
    for i, (case, probe, label) in enumerate(
        [
            ('terminal', PROBES[0], 'Terminal, both probes'),
            ('lateral', PROBES[0], 'Lateral, 0.9375 Å'),
            ('lateral', PROBES[1], 'Lateral, 1.09375 Å'),
        ]
    ):
        y = 2 - i
        fraction = float(direct_fraction(case, probe).lower)
        bands.plot([-5, 5], [y, y], lw=12, color=GREY, solid_capstyle='butt', zorder=0)
        bands.barh(y, 10 * fraction, left=-5 * fraction, height=0.22, color=TEAL)
        rows = receipt(probe, case='lateral')['approaches'][case]
        for u in range(-2, 3):
            measured = rows[f'direct_{u}']['status'] == 'measured'
            bands.scatter(
                2.5 * u,
                y,
                marker='o' if measured else 'X',
                c=INK if measured else RUST,
                s=64,
                edgecolors='white',
                lw=1,
                zorder=3,
            )
        bands.text(-5, y + 0.30, label, ha='left', va='center', fontsize=11, color=INK)
        bands.text(
            5,
            y + 0.30,
            f'{fraction:.2%}',
            ha='right',
            va='center',
            fontweight='bold',
            fontsize=11,
            color=TEAL,
        )
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    panel().savefig(args.output, dpi=165)
