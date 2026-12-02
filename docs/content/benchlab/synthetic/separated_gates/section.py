"""Draw the all-atom free space in the symmetry section of tetrahedron B."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon


def section_figure(
    xyz: np.ndarray,
    radii: np.ndarray,
    gates: dict[str, np.ndarray],
    probes: tuple[float, ...],
) -> Figure:
    """Show excluded probe-center positions, the two gates and the tested paths."""
    middle = (xyz[0] + xyz[1]) / 2
    triangle = np.array([xyz[2], middle, xyz[4]])[:, [0, 2]]
    left, right = (gates[g][[0, 2]] for g in ('AB', 'BC'))
    x = np.linspace(triangle[:, 0].min(), triangle[:, 0].max(), 1101)
    z = np.linspace(triangle[:, 1].min(), triangle[:, 1].max(), 251)
    xx: np.ndarray
    zz: np.ndarray
    xx, zz = np.meshgrid(x, z)
    clearance = np.minimum.reduce(
        [
            np.sqrt((xx - cx) ** 2 + cy**2 + (zz - cz) ** 2) - r
            for (cx, cy, cz), r in zip(xyz, radii)
        ]
    )
    free, blocked = '#c2e3d8', '#ead3ba'
    top = triangle[0, 1]
    critical_radius = np.hypot(xyz[1, 1], top) - radii[0]
    detour_radius = np.hypot(xyz[1, 1], 1.9) - radii[0]
    fig, grid = plt.subplots(
        len(probes), 1, figsize=(8.6, 4.5), sharex=True, squeeze=False
    )
    axes = grid[:, 0]
    for ax, probe in zip(axes, probes):
        border = Polygon(
            triangle,
            closed=True,
            facecolor='none',
            edgecolor='#393e45',
            linewidth=1.2,
            zorder=3,
        )
        ax.add_patch(border)
        mesh = ax.pcolormesh(
            xx,
            zz,
            clearance > probe,
            shading='nearest',
            cmap=ListedColormap([blocked, free]),
            vmin=0,
            vmax=1,
        )
        mesh.set_clip_path(border)
        ax.plot(*np.stack([left, right]).T, ':', color='#555963', linewidth=1.3)
        if probe < critical_radius:
            height = 1.9 if probe < detour_radius else top
            detour = np.array([left, [left[0], height], [right[0], height], right])
            ax.plot(*detour.T, color='#007557', linewidth=2.2)
        else:
            ax.plot([0, 0], [0, 2], '--', color='#9b382f', linewidth=2)
        for name, point in zip(('AB', 'BC'), (left, right)):
            ax.scatter(*point, color='#19466b', s=27, zorder=4)
            ax.annotate(
                name,
                point,
                xytext=(0, -13),
                textcoords='offset points',
                ha='center',
                color='#19466b',
                fontsize=9,
            )
        ax.set(xlim=(-8.4, 8.4), ylim=(-0.25, 2.3), ylabel='z (Å)', aspect='equal')
        ax.set_title(f'Probe radius {probe:.1f} Å', loc='left', fontsize=11)
        ax.spines[['top', 'right']].set_visible(False)
    axes[-1].set_xlabel('x (Å)')
    fig.legend(
        handles=[
            Patch(color=free, label='Free center positions'),
            Patch(color=blocked, label='Sterically excluded'),
            Line2D([], [], color='#007557', label='Clear detour'),
            Line2D(
                [],
                [],
                linestyle='--',
                color='#9b382f',
                label='Covered section at x = 0',
            ),
        ],
        loc='lower center',
        ncol=2,
        frameon=False,
        fontsize=9,
    )
    fig.subplots_adjust(left=0.08, right=0.98, top=0.94, bottom=0.23, hspace=0.48)
    return fig
