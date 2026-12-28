"""Plot the exact line profile and the projection of the roof obstruction."""

import argparse
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from devtools.benchlab import fold_roof_reference as ref
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.fold_roof_replay import REFERENCE
from devtools.benchlab.plot_shape_escape import ENCLOSED, INK, OPEN


def _angstroms(points):
    return np.array([[float(F(x) * 10) for x in p] for p in points])


def _line(ax, study):
    anchors = study['anchors']
    names = ['saved-0', 'left', 'right', 'saved-5']
    points = _angstroms([anchors[key]['point_nm'] for key in names])
    knots = np.linalg.norm(points - points[0], axis=1)
    d2 = np.array([100 * float(F(anchors[k]['fit2'])) for k in names])
    # On each span the squared limit before subtracting the radius is
    # a quadratic in arclength with leading coefficient one.
    s = np.unique(np.r_[np.linspace(knots[1] - 0.08, knots[2] + 0.08, 801), knots[1:3]])
    limit = np.sqrt(s**2 + np.interp(s, knots, d2 - knots**2)) - float(10 * ref.R)
    r = float(F(study['radii_nm'][1]) * 10)
    ax.plot(s, limit, color=INK, lw=2.2, label='Local fit limit')
    ax.fill_between(
        s,
        r,
        limit,
        where=limit > r,
        interpolate=True,
        color=OPEN,
        alpha=0.38,
        label='Probe fits',
    )
    ax.axhline(r, color=ENCLOSED, lw=1.5, ls='--', label='1.58 Å probe')
    for x, y in zip(knots[1:3], np.sqrt(d2[1:3]) - float(10 * ref.R), strict=True):
        ax.annotate(
            f'{y:.4f} Å',
            (x, y),
            xytext=(0, 7),
            textcoords='offset points',
            color=INK,
            ha='center',
        )
    ax.set(
        xlim=(s[0], s[-1]),
        ylim=(1.575, 1.597),
        yticks=[1.576, 1.58, 1.584, 1.588, 1.592, 1.596],
    )
    ax.set_xlabel('Distance along the retained line (Å)', labelpad=8, color=INK)
    ax.set_ylabel('Probe radius (Å)', color=INK)


def _roof(ax, study):
    screen = study['screen']
    path = _angstroms(study['anchors']['station']['exit_nm'])
    x, z = path[0, [0, 2]]
    top = path[-1, 2]
    col = 10 * float(F(screen['x_nm']))
    low = 10 * float(F(screen['minimum_z_nm']))
    edge = 10 * float(F(screen['left_roof_stop_nm']))
    far = x + (top - z) * (col - x) / (low - z)
    ax.fill(
        [x, edge, far], [z, top, top], color='#c3d2df', label='Straight exits to test'
    )
    ax.plot([col, col], [low, top], color=ENCLOSED, lw=4, label='Blocked for all y')
    ax.plot(path[:, 0], path[:, 2], color=OPEN, lw=2.6, label='Clear detour')
    ax.plot([x, far], [z, top], color=INK, ls=':', lw=1.2)
    ax.plot([-12, edge], [top, top], color=ENCLOSED, lw=4, solid_capstyle='butt')
    ax.scatter([x, path[-1, 0]], [z, top], s=43, color=OPEN, zorder=4)
    ax.text(-8, top + 0.12, 'Roof', color=ENCLOSED, ha='center')
    ax.text(4, top + 0.12, 'Mouth', color=OPEN, ha='center')
    ax.text(x, 2.73, 'Start', color=OPEN, ha='center')
    ax.text(col + 0.5, low - 0.22, f'{low:.3f} Å', color=ENCLOSED)
    ax.set(xlim=(-12, 17), ylim=(2.54, 6.49), xticks=[-11, -8, -5, 0, 4, 8, 12, 16])
    ax.set_xlabel('Position along x (Å)', labelpad=8, color=INK)
    ax.set_ylabel('Height z (Å)', color=INK)


def draw() -> Figure:
    """Use the frozen reference without querying DFND or approximating the decisions."""
    data = _read(ref.ROOT / 'fold_roof_reference_v1.json.gz', REFERENCE)['cases']
    fig = Figure(figsize=(11.8, 4.55), layout='constrained')
    line, screen = fig.subplots(1, 2)
    _line(line, data['folded_corner'])
    _roof(screen, data['covered_groove'])
    for ax, label in [
        (line, 'Folded corner  ·  Two free spans'),
        (screen, 'Partial roof  ·  No straight exit at 1.4 Å'),
    ]:
        ax.set_title(label, loc='left', weight='bold', color=INK, pad=14)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=INK, pad=5)
        ax.grid(axis='y', color='#d9e2e8', lw=0.8)
        ax.set_axisbelow(True)
        ax.legend(
            loc='upper center',
            bbox_to_anchor=(0.5, -0.19),
            ncol=3,
            fontsize=9,
            frameon=False,
            labelcolor=INK,
            columnspacing=1.1,
            handlelength=2,
        )
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    draw().savefig(args.output, dpi=150)
