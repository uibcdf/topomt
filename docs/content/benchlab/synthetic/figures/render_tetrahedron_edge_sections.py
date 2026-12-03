"""Draw exact circular cross sections for the two isolated carbon tetrahedra."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch, Polygon


def render(output: Path) -> None:
    """Draw the excluded disks clipped to the intervening plane triangle."""
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.8), layout='constrained')
    gate = [(-2, 0), (2, 0), (0, 2)]
    detour = [(0, 0), (0, 6), (3, 0)]
    free, left, right = '#89dfaf', '#b3c6dc', '#e5c8aa'
    cases = [
        (gate, 1.0, 'B · 1.0 Å probe'),
        (gate, 1.4, 'B · 1.4 Å probe'),
        (detour, 1.4, 'Detour · 1.4 Å probe'),
    ]
    for ax, (triangle, probe, title) in zip(axes, cases, strict=True):
        ax.set_aspect('equal')
        ax.set_title(title)
        ax.set_xlabel('y (Å)')
        ax.set_ylabel('z (Å)')
        section = Polygon(triangle, facecolor=free)
        ax.add_patch(section)
        for center, color in zip(triangle[:2], [left, right], strict=True):
            ball = Circle(center, 1.7 + probe, facecolor=color, edgecolor='#555e63')
            ball.set_clip_path(section)
            ax.add_patch(ball)
        for center in triangle[:2]:
            boundary = Circle(center, 1.7 + probe, fill=False, edgecolor='#555e63')
            boundary.set_clip_path(section)
            ax.add_patch(boundary)
        ax.add_patch(Polygon(triangle, fill=False, edgecolor='#24292e', linewidth=1.6))
        for label, (y, z) in zip(('P', 'Q', 'M'), triangle, strict=True):
            ax.plot(y, z, 'o', color='#24292e', markersize=3)
            ax.annotate(label, (y, z), xytext=(3, 4), textcoords='offset points')
        if triangle == detour:
            ax.plot(1.4, 2.9, 'o', color='#115e41', markersize=5)
        ax.set_xlim(
            min(v[0] for v in triangle) - 0.5, max(v[0] for v in triangle) + 0.6
        )
        ax.set_ylim(-0.4, max(v[1] for v in triangle) + 0.6)
        ax.spines[['top', 'right']].set_visible(False)
    fig.legend(
        handles=[
            Patch(facecolor=free, label='Free section'),
            Patch(facecolor=left, label='Excluded by P'),
            Patch(facecolor=right, label='Excluded by Q'),
        ],
        loc='outside lower center',
        ncols=3,
        frameon=False,
    )
    fig.savefig(output, dpi=170, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    render(Path(__file__).with_name('tetrahedron_edge_sections.png'))
