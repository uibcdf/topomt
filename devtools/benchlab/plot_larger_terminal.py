"""Compare the recess shares of usable volume and curved wall at fixed probes."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter

from devtools.benchlab.terminal_recess import receipt
from devtools.benchlab.trench_recess import PROBES

INK = '#1e364b'
GREEN = '#04756c'
BLUE = '#445ca0'


def contributions(probe: F, case: str, plane: str = 'neck') -> tuple[float, float]:
    """Read the fractional shares beyond one cut or in the enclosed region."""
    row = receipt(probe, case=case)
    cut = row['slices'][plane]
    if 'parts' in cut:
        front, room = [cut['parts'][k] for k in ('course', 'recess')]
    else:
        front, room = sorted(
            row['parents'].values(), key=lambda p: not p['opening_ids']
        )

    def bounds(record):
        vol = tuple(map(F, record['volume_nm3']))
        wall = tuple(
            sum(map(F, col)) for col in zip(*record['walls_nm2'].values(), strict=True)
        )
        return vol, wall

    values = []
    for (f0, f1), (r0, r1) in zip(bounds(front), bounds(room), strict=True):
        if min(f0, r0) <= 0:
            raise ArithmeticError('Expected two positive contributions')
        lo = r0 / (r0 + f1)
        hi = r1 / (r1 + f0)
        if hi - lo > F(1, 10**8) or round(1000 * lo) != round(1000 * hi):
            raise ArithmeticError('Unresolved displayed contribution')
        values.append(float((lo + hi) / 2))
    return values[0], values[1]


def panel() -> Figure:
    """Show the share on the far side of the entrance, keeping the denominator explicit."""
    fig = Figure(figsize=(10.2, 4.35))
    axes = fig.subplots(1, 2)
    fig.subplots_adjust(left=0.142, right=0.968, wspace=0.16, top=0.79, bottom=0.18)
    for i, (ax, case, title) in enumerate(
        zip(
            axes,
            ('terminal', 'larger_terminal'),
            ('Original interior', 'Enlarged interior'),
            strict=True,
        )
    ):
        ax.set_title(
            title, loc='left', color=INK, fontsize=13, fontweight='bold', pad=13
        )
        ax.set_xlim(0, 0.596)
        ax.set_ylim(-0.52, 3.52)
        ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.set_yticks(
            [3, 2, 1, 0], labels=[str(float(r * 10)) for r in PROBES] if i == 0 else []
        )
        if i == 0:
            ax.set_ylabel('Probe radius (Å)', color=INK, labelpad=13, fontsize=11)
        ax.tick_params(axis='both', length=0, labelcolor=INK, pad=6)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='x', color='#dce5e9', linewidth=0.8)
        ax.axhline(1.5, linestyle='--', linewidth=1, color='#627283')
        for j, probe in enumerate(PROBES):
            for dy, value, color in zip(
                [0.16, -0.16], contributions(probe, case), [GREEN, BLUE], strict=True
            ):
                y = 3 - j + dy
                ax.barh(y, value, 0.23, color=color)
                ax.text(
                    value + 0.011,
                    y,
                    f'{value:.1%}',
                    va='center',
                    ha='left',
                    color=color,
                    fontsize=10,
                )
    fig.legend(
        axes[0].patches[:2],
        ['Share of center volume', 'Share of curved wall area'],
        ncols=2,
        loc='upper center',
        frameon=False,
        fontsize=11,
        labelcolor=INK,
    )
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    panel().savefig(args.output, dpi=162)
