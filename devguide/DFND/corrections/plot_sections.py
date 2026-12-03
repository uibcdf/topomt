"""Draw the two analytic x=0 sections in the DFND corrections checkpoint."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Polygon


def render(output: Path) -> None:
    """Plot the simultaneous-contact heights in B and the single-atom barrier."""
    fig, (gate, wall) = plt.subplots(1, 2, figsize=(9, 4), layout='constrained')
    for ax in (gate, wall):
        ax.set(aspect='equal', xlim=(-2.7, 2.65), ylim=(-0.45, 3.25))
        ax.set(xlabel='y (Å)', ylabel='z (Å)', xticks=range(-2, 3), yticks=range(4))
        ax.spines[['top', 'right']].set_visible(False)

    gate.set_title('B · contact with atoms 1 and 2')
    wall.set_title('Cell 1–3–5–10 · probe 1.4 Å')
    wall.add_patch(Circle((-2, 0), 3.10, facecolor='#d8e7ef', edgecolor='#447591'))
    sections = [
        (gate, [(-2, 0), (2, 0), (0, 2)], '#f0f2f4'),
        (wall, [(-2, 0), (0, 2), (-2, 2)], '#8bb6c8'),
    ]
    for ax, triangle, color in sections:
        ax.add_patch(Polygon(triangle, facecolor=color, edgecolor='#202d36', lw=1.5))
        ax.scatter(*zip(*triangle), color='#202d36', s=18, zorder=4)

    y = np.linspace(-0.55, 0.55, 200)
    for probe, color, label_at in [
        (1.0, '#147250', (-2.58, 1.48)),
        (1.4, '#9d331e', (0.24, 2.92)),
    ]:
        radius = 1.70 + probe
        for center in (-2, 2):
            gate.plot(y, np.sqrt(radius**2 - (y - center) ** 2), color=color, lw=1.2)
        height = np.sqrt(radius**2 - 2**2)
        gate.scatter(0, height, color=color, s=22, zorder=5)
        gate.annotate(
            f'{probe:.1f} Å probe\nh = {height:.3f} Å',
            (0, height),
            xytext=label_at,
            fontsize=9,
            color=color,
            arrowprops={'arrowstyle': '-', 'color': color, 'lw': 0.8},
        )
    gate.annotate(
        'Midpoint of 3–5',
        (0, 2),
        xytext=(0.7, 1.87),
        fontsize=9,
        arrowprops={'arrowstyle': '-', 'lw': 0.8},
    )
    for ax in (gate, wall):
        ax.annotate('1', (-2, 0), xytext=(-8, -12), textcoords='offset points')
    gate.annotate('2', (2, 0), xytext=(3, -12), textcoords='offset points')
    wall.annotate(
        'Midpoint of 3–5', (0, 2), xytext=(6, 3), textcoords='offset points', fontsize=9
    )
    wall.annotate(
        'Midpoint of 3–10',
        (-2, 2),
        xytext=(-12, 8),
        textcoords='offset points',
        fontsize=9,
    )
    wall.text(0.15, 0.34, 'Atom 1\nexclusion', color='#25536a', fontsize=9, ha='center')
    fig.savefig(output, dpi=160, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    render(parser.parse_args().output)
