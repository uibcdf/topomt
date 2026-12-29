"""Draw the sector graphs with separate parallel crossings and physical exits."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from devtools.benchlab import pass_restriction_reference as ref
from devtools.benchlab import pass_restrictions as study

INK, UPPER, LOW, EXIT = '#163048', '#456c9b', '#097967', '#b94123'


def panel(case: str, index: int) -> tuple[F, list[str], int]:
    """Read the divider fragments and count physical side windows on each half."""
    row = study.receipt(case)['layers'][index]
    sectors = ref.read(case)['layers'][index]['sectors']
    left, right = [
        len(sectors['low_' + name]['physical_exit_witnesses']) for name in study.SIDES
    ]
    if left != right or not {'left', 'right', 'upper'} <= row['links'].keys():
        raise ArithmeticError('The schematic requires matched sides and a high bypass')
    return (
        F(row['cap_nm']),
        sorted(row['links'].keys() - {'left', 'right', 'upper'}),
        left,
    )


def _draw(ax, title, record):
    height, passes, windows = record
    ax.set(xlim=(-2.05, 2.05), ylim=(-0.98, 3.45))
    ax.axis('off')

    def label(x, y, text, color=INK, **opts):
        ax.text(x, y, text, ha='center', va='center', color=color, **opts)

    label(0, 3.2, title, size=12, weight='bold')
    label(0, 2.85, f'Height {float(10 * height):.5f} Å', size=10)
    ax.axhspan(-0.57, 0.84, color='#e9f6f0')
    ax.axhline(0.84, ls='--', color='#678c82', lw=1.2)
    ax.plot([-1, -1, 1, 1], [0, 1.55, 1.55, 0], color=UPPER, lw=3)
    label(0, 1.83, 'Upper route', UPPER, weight='bold', size=10)
    for x in (-1, 1):
        ax.annotate(
            '',
            xy=(x, 2.42),
            xytext=(x, 1.55),
            arrowprops=dict(arrowstyle='-|>', lw=2, color=EXIT),
        )
        ax.scatter(
            x, [1.55], s=104, facecolors='white', edgecolors=UPPER, lw=2, zorder=4
        )
        if windows:
            ax.annotate(
                '',
                xy=(1.88 * x, 0),
                xytext=(x, 0),
                arrowprops=dict(arrowstyle='-|>', lw=2, color=EXIT),
            )
            label(x * 1.53, 0.24, f'×{windows}', EXIT, weight='bold', size=10)
    if len(passes) == 2:
        for sign, text in ((1, 'North'), (-1, 'South')):
            ax.annotate(
                '',
                xy=(1, 0),
                xytext=(-1, 0),
                arrowprops=dict(
                    arrowstyle='-',
                    lw=2.7,
                    color=LOW,
                    connectionstyle=f'arc3,rad={-0.24 * sign}',
                ),
            )
            label(0, 0.46 * sign, text, LOW, size=10, weight='bold')
    elif passes:
        ax.plot([-1, 1], [0, 0], color=LOW, lw=3)
        label(0, 0.26, passes[0].title(), LOW, size=10, weight='bold')
    else:
        label(0, 0, 'No low pass', size=10)
    ax.scatter([-1, 1], [0, 0], s=124, color=LOW, zorder=4)
    label(0, -0.81, f'{2 * windows} side windows', size=11, weight='bold')


def plot(output: Path) -> None:
    """Render the three distinct patterns in the four registered comparisons."""
    high = panel('symmetric', 1)
    if high != panel('asymmetric', 1):
        raise ArithmeticError('The two high cuts require separate diagrams')
    fig = Figure(figsize=(10.8, 4.55))
    axes = fig.subplots(1, 3)
    fig.subplots_adjust(left=0.025, right=0.975, bottom=0.15, top=0.86, wspace=0.05)
    fig.text(
        0.5,
        0.913,
        'Three ways to connect the same two depressions',
        ha='center',
        color=INK,
        size=16,
        weight='bold',
    )
    _draw(axes[0], 'Symmetric floor', panel('symmetric', 0))
    _draw(axes[1], 'Northern row moved', panel('asymmetric', 0))
    _draw(axes[2], 'Either floor', high)
    keys = [
        (LOW, 'Below the height limit'),
        (UPPER, 'Requires a climb'),
        (EXIT, 'Access to the same mouth'),
    ]
    fig.legend(
        handles=[Line2D([], [], color=c, lw=3, label=s) for c, s in keys],
        ncol=3,
        frameon=False,
        loc='lower center',
        labelcolor=INK,
        fontsize=11,
        bbox_to_anchor=(0.5, 0.02),
    )
    fig.savefig(output, dpi=160)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    plot(args.output)
