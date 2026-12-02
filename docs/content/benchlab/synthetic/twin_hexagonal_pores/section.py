"""Plot the space available to the probe center in the middle of the pores."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PatchCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Polygon
from scipy.spatial import ConvexHull


def section_figure(
    xyz: np.ndarray,
    radii: np.ndarray,
    rings: tuple[np.ndarray, np.ndarray],
    probe: float,
) -> Figure:
    """Intersect every expanded carbon sphere with the plane y = 0 (angstroms)."""
    fig, ax = plt.subplots(figsize=(8.2, 5.2), layout='constrained')
    hull = ConvexHull(xyz[:, [0, 2]])
    ax.add_patch(
        Polygon(
            xyz[hull.vertices][:, [0, 2]],
            facecolor='#f2f0eb',
            edgecolor='#737777',
            linewidth=1,
        )
    )
    colors = ('#cae8f2', '#fbe1ba')
    for ring, color in zip(rings, colors):
        ax.add_patch(Polygon(ring, facecolor=color, edgecolor='none'))

    # Identical cross-sections occur for the two wall layers at y = ±2.
    sections = {}
    for serial, ((x, y, z), r) in enumerate(zip(xyz, radii), 1):
        squared = (r + probe) ** 2 - y**2
        if squared <= 0:
            continue
        interior = serial <= 16 and serial not in (1, 2, 7, 12)
        sections[x, z, np.sqrt(squared)] = interior
    for interior, color in [(False, '#a0a9ab'), (True, '#59676b')]:
        discs = [
            Circle((x, z), r)
            for (x, z, r), core in sections.items()
            if core == interior
        ]
        ax.add_collection(PatchCollection(discs, facecolor=color, edgecolor='none'))

    for x, color in [(-4, '#166081'), (4, '#ad5611')]:
        ax.plot(x, 0, 'o', ms=10, color=color, markeredgecolor='white', zorder=3)
        ax.plot(x, 0, '.', ms=3, color='white', zorder=4)
    ax.set(
        xlim=(-20, 20),
        ylim=(-12.3, 12.3),
        xlabel='x (Å)',
        ylabel='z (Å)',
        aspect='equal',
        title='Probe-center cross-section at y = 0 Å',
    )
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(
        handles=[
            Patch(facecolor=colors[0], label='Left lumen'),
            Patch(facecolor=colors[1], label='Right lumen'),
            Patch(facecolor='#a0a9ab', label='Wall and outer carbons'),
            Patch(facecolor='#59676b', label='Interior carbons'),
            Line2D(
                [],
                [],
                marker='o',
                linestyle='none',
                color='#31434c',
                label='End-to-end path',
            ),
        ],
        loc='upper center',
        bbox_to_anchor=(0.5, -0.19),
        ncol=3,
        frameon=False,
    )
    return fig
