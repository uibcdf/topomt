"""Plot the measured U control using exact plane choices and display-only disks."""

import argparse
import gzip
import json
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.patches import Circle

from devtools.benchlab import u_section_reference as ref

INK = '#16324a'
WALL = '#d8e1e8'
FREE = '#e3fbf3'
GREEN = '#007765'
ORANGE = '#b54b19'


def _disks(ax, model, axis, offset):
    ax.set_facecolor(FREE)
    for a in model.atoms:
        center = [10 * float(x) for x in a.center]
        distance = center.pop(axis) - offset
        radius2 = (10 * float(a.radius + model.probe)) ** 2 - distance**2
        if radius2 > 0:
            ax.add_patch(
                Circle((center[0], center[1]), sqrt(radius2), color=WALL, lw=0)
            )
    ax.set(aspect='equal', xlim=(-9, 9), xticks=[-9, -4.5, 0, 4.5, 9])
    ax.tick_params(colors=INK, labelsize=9, length=3)
    for spine in ax.spines.values():
        spine.set_color('#8595a5')


def _draw(case):
    model = ref.model('window')
    if case['physical']['model_sha256'] != model.digest:
        raise ValueError('Unexpected model for the U sections')
    fig = Figure(figsize=(11.4, 6.15), dpi=155, facecolor='white')
    fig.text(
        0.05,
        0.935,
        'Which arm reaches the side window at this height?',
        size=19,
        weight='bold',
        color=INK,
    )
    fig.text(
        0.05,
        0.884,
        'Probe radius 1.4 Å     /     Pale green shows free center positions. Gray shows excluded space.',
        size=11,
        color=INK,
    )
    front = fig.add_axes((0.059, 0.238, 0.445, 0.55))
    _disks(front, model, 1, 0)
    front.set(ylim=(0, 12), yticks=[0, 3, 6, 9, 12], xlabel='x (Å)', ylabel='z (Å)')
    front.set_title('U-shaped path at y = 0', color=INK, weight='bold', size=12, pad=9)
    path = [[10 * float(F(q)) for q in p] for p in case['path_nm']]
    front.plot([p[0] for p in path], [p[2] for p in path], color=INK, lw=1.8)
    for key, bottom, color in [('z7.5', 0.493, ORANGE), ('z6', 0.104, GREEN)]:
        row = case['observed']['cuts'][key]
        z = 10 * float(F(row['stations_nm']['left'][2]))
        front.axhline(z, color=color, ls='--', lw=1.4)
        ax = fig.add_axes((0.565, bottom, 0.4, 0.293))
        _disks(ax, model, 2, z)
        ax.set(ylim=(-4.5, 4.5), yticks=[-4.5, 0, 4.5], ylabel='y (Å)')
        if key == 'z6':
            ax.set_xlabel('x (Å)')
        arms = [k for k, v in row['reachable'].items() if case['labels']['side'] in v]
        access = {
            ('left', 'right'): 'Both arms reach the window',
            ('right',): 'Only the right arm reaches the window',
        }[tuple(sorted(arms))]
        ax.set_title(
            f'z = {z:g} Å   /   {access}',
            fontsize=10.5,
            color=color,
            weight='bold',
            pad=7,
        )
        for arm, p in row['stations_nm'].items():
            x = 10 * float(F(p[0]))
            marker = 'o' if row['reachable'][arm] else 'X'
            ax.plot(x, 0, marker=marker, color=color, ms=7)
            front.plot(x, z, marker=marker, color=color, ms=7)
        ax.plot(9, 0, marker='>', color=INK, ms=8, clip_on=False)
    fig.text(
        0.062, 0.119, '●   Reaches the window at this height', color=INK, fontsize=10
    )
    fig.text(0.062, 0.078, '×   Requires a change in height', color=INK, fontsize=10)
    fig.text(0.062, 0.037, '▶   Side window on the right face', color=INK, fontsize=10)
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new file for the plot')
    raw = (ref.ROOT / 'devguide/evidence/dfnd_u_sections_v1.json.gz').read_bytes()
    _draw(json.loads(gzip.decompress(raw))['cases']['window']).savefig(args.output)
