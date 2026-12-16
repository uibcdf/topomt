"""Show a ray, its obstruction and a verified detour in the four-arm crossing."""

import argparse
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.patches import Circle

from devtools.benchlab.atomic_junction_reference import atomic_fixture
from devtools.benchlab.plot_u_sections import FREE, GREEN, INK, ORANGE, WALL
from devtools.benchlab.route_escape import Station, one_turn


def draw() -> Figure:
    """Draw the two exact sections, converting to angstroms only for display."""
    model, _, _ = atomic_fixture('four_arm_crossing')
    fig = Figure(figsize=(11, 4.3), dpi=145, facecolor='white')
    fig.text(
        0.055,
        0.89,
        'When a straight ray hits a wall, can the probe turn?',
        size=18,
        color=INK,
        weight='bold',
    )
    fig.text(
        0.055,
        0.81,
        'Four-arm crossing    /    Probe radius 0.9375 Å    /    Green shading shows allowed center positions.',
        size=11,
        color=INK,
    )
    for i, delta in enumerate((F('0.032'), F('0.040'))):
        p = (delta, F(0), F(0))
        at = Station(model, p)
        d = (0, 1, 0)
        step = one_turn(at, (0, 0, 1), d)
        if at.shoot(d) is not None or bool(step) != (i == 0):
            raise ValueError('Changed geometric control')
        ax = fig.add_axes((0.064 + 0.49 * i, 0.27, 0.406, 0.39), facecolor=FREE)
        first = 5.0
        for atom in model.atoms:
            x, y, z = atom.center
            r2 = (atom.radius + model.probe) ** 2 - (x - delta) ** 2
            if r2 <= 0:
                continue
            ax.add_patch(
                Circle((10 * float(y), 10 * float(z)), 10 * sqrt(r2), color=WALL, lw=0)
            )
            if z * z <= r2 and y > 0:
                first = min(first, 10 * (float(y) - sqrt(r2 - z * z)))
        ax.set(
            xlim=(-0.18, 5),
            ylim=(-1, 1),
            aspect='equal',
            xticks=[0, 2.5, 5],
            yticks=[-1, 0, 1],
            xlabel='Distance toward north mouth (Å)',
        )
        ax.tick_params(colors=INK, labelsize=9)
        ax.set_ylabel('z (Å)', color=INK)
        for spine in ax.spines.values():
            spine.set_color('#8595a5')
        if step:
            q, end = step
            h = float(q[2] * 10)
            ax.plot(
                [0, 0, float(end[1] * 10)],
                [0, h, h],
                lw=2,
                color=GREEN,
                label='One turn',
            )
            ax.plot(5, h, '>', color=GREEN, ms=7, clip_on=False)
        ax.plot([0, first], [0, 0], ls='--', lw=2, color=ORANGE)
        ax.plot(first, 0, 'X', color=ORANGE, ms=8)
        ax.plot(0, 0, 'o', color=INK, ms=6)
        ax.set_title(
            'x = 0.32 Å     /     A short turn works'
            if step
            else 'x = 0.40 Å     /     No passage in this plane',
            color=INK,
            weight='bold',
            fontsize=11,
            pad=8,
        )
    fig.text(0.065, 0.062, '●   Starting center', color=INK, fontsize=10)
    fig.text(0.31, 0.062, '×   First contact along the ray', color=ORANGE, fontsize=10)
    fig.text(0.64, 0.062, '▶   Verified path to the opening', color=GREEN, fontsize=10)
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a fresh output path')
    draw().savefig(args.output)
