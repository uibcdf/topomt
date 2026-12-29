"""Render the central longitudinal section and a close-up of the neck."""

import argparse
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle

from devtools.benchlab import terminal_reference as ref
from devtools.benchlab.terminal_recess import receipt
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, fixture

INK, DISK, WATER, SEALED = '#15354a', '#dfe7ed', '#89dbce', '#ffca82'
GATE = '#ae3331'


def panel(probe: F) -> tuple[float, str]:
    """Read the area in Å² and the owner of the original recess center."""
    row = receipt(probe)
    owner = row['positions']['recess']['feature_id']
    section = row['slices']['neck']
    if section['status'] == 'separating':
        area = float(F(section['area_nm2'][0])) * 100
    elif ref.area(probe, 'neck').upper == 0:
        area = 0.0
    else:
        raise ArithmeticError('Missing measurement for a free station')
    return area, owner


def _plane(ax, model, axis, offset):
    ax.set_aspect('equal')
    ax.axis('off')
    for atom in model.atoms:
        x, y, z = (q / H for q in atom.center)
        r2 = ((atom.radius + model.probe) / H) ** 2 - ((x, y)[axis] - offset) ** 2
        if r2 > 0:
            center = (float((y, x)[axis]), float(z))
            ax.add_patch(Circle(center, sqrt(float(r2)), color=DISK, lw=0))
            if (x, y)[axis] == offset:
                ax.plot(*center, marker='o', ms=3.5, color='#688396', zorder=3)


def plot(output: Path) -> None:
    """Draw two true center sections, clipping every expanded atom to each plane."""
    fig = Figure(figsize=(10.6, 6.6), facecolor='white')
    for j, probe in enumerate((PROBES[0], PROBES[2])):
        model = fixture('terminal', probe)
        area, owner = panel(probe)
        blocked = area == 0
        base = 0.555 - j * 0.46
        ax = fig.add_axes((0.045, base, 0.695, 0.305))
        ax.set(xlim=(-4, 7), ylim=(-3, 0))
        ax.add_patch(Rectangle((-4, -3), 11, 3, color=WATER))
        if blocked:
            ax.add_patch(Rectangle((4, -3), 3, 3, color=SEALED))
        _plane(ax, model, 1, 0)
        ax.axvline(4, color=GATE, lw=1.6, ls='--')
        for x in (-2, 0, 2):
            ax.annotate(
                '',
                xy=(x, 0.17),
                xytext=(x, -0.5),
                annotation_clip=False,
                arrowprops=dict(arrowstyle='-|>', color=INK, lw=1.6),
            )
        ax.text(0, 0.30, 'One exterior opening', ha='center', color=INK, fontsize=10)
        ax.text(4, 0.30, 'Neck', ha='center', color=GATE, weight='bold', fontsize=10)
        ax.text(5.6, 0.30, 'Recess', ha='center', color=INK, fontsize=10)
        course = receipt(probe)['positions']['middle']['feature_id']
        ax.text(0, -0.76, course, ha='center', va='center', color=INK, weight='bold')
        ax.text(5.5, -1.5, owner, ha='center', va='center', color=INK, weight='bold')
        if blocked:
            ax.plot(4, -1, 'x', mew=2.5, ms=9, color=GATE, zorder=4)
        title = (
            'The recess is enclosed' if blocked else 'The recess reaches the opening'
        )
        fig.text(
            0.045,
            base + 0.395,
            f'Probe radius {float(10 * probe):g} Å    /    {title}',
            fontsize=13,
            weight='bold',
            color=INK,
        )
        zoom = fig.add_axes((0.775, base, 0.19, 0.305))
        zoom.set(xlim=(-0.25, 0.25), ylim=(-1.25, -0.75))
        zoom.add_patch(Rectangle((-0.25, -1.25), 0.5, 0.5, color=WATER))
        _plane(zoom, model, 0, 4)
        if blocked:
            zoom.plot(0, -1, 'x', ms=10, mew=2.5, color=GATE)
        zoom.set_title(
            f'Free area {area:.3f} Å²', fontsize=11, color=INK, weight='bold', pad=10
        )
    fig.text(
        0.045,
        0.032,
        'Side view at y = 0     •     Gray excludes the center     •     Dots mark in-plane atoms',
        color=INK,
        fontsize=10,
    )
    fig.text(0.87, 0.032, 'Neck at x = 10 Å', ha='center', color=INK, fontsize=10)
    fig.savefig(output, dpi=160)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    plot(args.output)
