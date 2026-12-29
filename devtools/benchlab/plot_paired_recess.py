"""Render the measured center volumes with the same scale on every row."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.paired_recess import receipt
from devtools.benchlab.trench_recess import PROBES


def volumes(probe: F) -> tuple[float, float, float]:
    """Read the two outer parts and their common complement in cubic angstroms."""
    zones = receipt(probe)['slices']['neck']['zones']

    def value(k):
        lo, hi = map(F, zones[k]['volume_nm3'])
        if round(1000 * lo, 3) != round(1000 * hi, 3):
            raise ArithmeticError('Display precision exceeds the measurement')
        return float(500 * (hi + lo))

    return value('left'), value('common'), value('right')


def render(output: Path) -> None:
    """Draw a proportional allocation, with a line marking each blocked plane."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    fig, ax = plt.subplots(figsize=(10, 4.4))
    fig.subplots_adjust(left=0.015, right=0.985, top=0.975, bottom=0.025)
    ink = '#19384a'
    green = '#086e69'
    blue = '#32639a'
    orange = '#ae4621'
    ax.set_xlim(-342, 325)
    ax.set_ylim(-1.15, 4.5)
    ax.set_axis_off()

    def label(x, y, s, color=ink, **kw):
        ax.text(x, y, s, va='center', color=color, **kw)

    label(-332, 4.14, 'Probe (Å)', fontsize=11, weight='bold')
    label(
        0,
        4.14,
        'Volume available to the probe center (Å³)',
        ha='center',
        fontsize=12,
        weight='bold',
    )
    label(311, 4.14, 'Total', ha='right', fontsize=11, weight='bold')
    for j, r in enumerate(PROBES):
        y = 3.44 - j * 0.92
        if j >= 2:
            y -= 0.40
        a, m, b = volumes(r)
        edge = blue if j < 2 else orange
        label(-332, y, str(float(10 * r)), fontsize=11)
        label(311, y, f'{a + m + b:.3f}', ha='right', fontsize=11)
        for x, width, c in [
            (-m / 2 - a, a, edge),
            (-m / 2, m, green),
            (m / 2, b, edge),
        ]:
            ax.add_patch(Rectangle((x, y - 0.32), width, 0.64, color=c, lw=0))
            label(
                x + width / 2,
                y,
                f'{width:.1f}',
                color='white',
                ha='center',
                weight='bold',
                fontsize=10,
            )
        if j >= 2:
            for x in [-m / 2, m / 2]:
                ax.plot([x, x], [y - 0.38, y + 0.38], lw=2, color=ink)
    ax.axhline(1.86, xmin=0.016, xmax=0.98, color='#b7c4c7', lw=1)
    for x, c, s in [
        (-331, blue, 'Connected recess'),
        (-105, green, 'Exposed trench'),
        (104, orange, 'Enclosed recess'),
    ]:
        ax.add_patch(Rectangle((x, -0.935), 12, 0.19, color=c))
        label(x + 20, -0.84, s, fontsize=10)
    fig.savefig(output, dpi=170, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    render(parser.parse_args().output)
