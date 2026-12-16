"""Plot the two limiting rows and the access band in the side-window U."""

import argparse
from fractions import Fraction as F
from math import atan, degrees, hypot, sqrt
from pathlib import Path

from matplotlib.figure import Figure

from devtools.benchlab import u_section_reference as base
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.plot_u_sections import GREEN, INK, ORANGE, _disks

BLUE = '#345fa7'
BAND = '#ceefe5'


def _draw():
    data = _read(
        base.ROOT / 'devguide/evidence/dfnd_u_tilt_v1.json.gz',
        'b6761f1552c3bb02f91be01af71f38e1a646305c393985fd709f32fe5897ec7f',
    )
    model = base.model('window')
    if model.digest != data['model_sha256']:
        raise ValueError('Changed U')
    bounds = [float(F(data['band'][row]['slope'][0])) for row in ('lip', 'central')]
    degrees_lo, degrees_hi = [degrees(atan(m)) for m in bounds]
    fig = Figure(figsize=(12, 5.95), dpi=145, facecolor='white')
    fig.text(
        0.053,
        0.915,
        'A narrow range of tilts opens a path to the side window',
        color=INK,
        size=18,
        weight='bold',
    )
    fig.text(
        0.053,
        0.856,
        'Left arm at 5.5 Å    /    Probe radius 1.4 Å    /    Each tilt rotates the plane through the same point.',
        color=INK,
        size=11,
    )
    ax = fig.add_axes((0.065, 0.205, 0.41, 0.55))
    _disks(ax, model, 1, 0)
    ax.set(ylim=(0, 12), yticks=(0, 3, 5.5, 9, 12), xlabel='x (Å)', ylabel='z (Å)')
    ax.set_title(
        'A    Traces of three planes at y = 0',
        color=INK,
        loc='left',
        size=12,
        weight='bold',
        pad=15,
    )
    for x, label in ((-4.5, 'MOU-1'), (4.5, 'MOU-2')):
        ax.text(x, 11.4, label, ha='center', color=INK, fontsize=9)
    ax.text(
        9.36, 7.5, 'MOU-3', ha='left', va='center', color=GREEN, fontsize=9, rotation=90
    )
    ax.fill_between(
        [-4.5, 9],
        [5.5, 5.5 + 13.5 * bounds[0]],
        [5.5, 5.5 + 13.5 * bounds[1]],
        color='#89d7c3',
    )
    for case in ('horizontal', 'high', 'low'):
        key = 'left/5.5/' + case
        p = data['predictions'][key]
        a, b = [
            (10 * float(F(q[0])), 10 * float(F(q[2])))
            for q in (p['position_nm'], p['ends'][1]['endpoint_nm'])
        ]
        reached = data['cuts'][key]['reachable'] == [data['labels']['side']]
        color = GREEN if reached else ORANGE
        ax.plot(
            [a[0], b[0]], [a[1], b[1]], color=color, ls='-' if reached else '--', lw=1.9
        )
        if reached:
            ax.plot(*b, '>', ms=8, color=GREEN, clip_on=False, zorder=4)
        else:
            ax.plot(
                *[10 * float(F(v)) for v in p['ends'][1]['barrier_nm']],
                marker='X',
                ms=8,
                color=ORANGE,
                clip_on=False,
                zorder=4,
            )
    ax.plot(-4.5, 5.5, 'o', color=INK, ms=7)
    ax.text(-4.5, 4.83, 'Station', color=INK, ha='center', va='top', size=10)
    ax.text(0, 10.35, 'Central row', color=INK, ha='center', size=9)
    ax.text(7.7, 3.85, 'Lip', color=INK, ha='center', size=10)
    chart = fig.add_axes((0.581, 0.205, 0.37, 0.55))
    chart.set_title(
        'B    Clearance past each row',
        loc='left',
        weight='bold',
        size=12,
        pad=15,
        color=INK,
    )
    slopes = [i / 1600 for i in range(401)]
    angles = [degrees(atan(m)) for m in slopes]
    r = 10 * float(model.atoms[0].radius + model.probe)
    h = sqrt(r * r - 1.5**2)
    chart.axvspan(degrees_lo, degrees_hi, color=BAND)
    chart.axhline(0, color=INK, lw=1)
    for offset, run, color, label in (
        (2.5, 13.5, BLUE, 'Lip'),
        (3.5, -4.5, ORANGE, 'Central row'),
    ):
        values = [(offset + run * m) / hypot(1, m) - h for m in slopes]
        chart.plot(angles, values, color=color, lw=2.3, label=label)
    chart.plot(
        [degrees_lo, degrees_hi],
        [0, 0],
        marker='o',
        ls='',
        markeredgecolor=INK,
        markerfacecolor='white',
        ms=6,
    )
    chart.set(
        xlim=(0, angles[-1]),
        xticks=range(0, 15, 2),
        ylim=(-0.78, 3.02),
        xlabel='Tilt from horizontal (degrees)',
        ylabel='Signed clearance at y = 0 (Å)',
    )
    chart.text(
        (degrees_lo + degrees_hi) / 2,
        2.47,
        'Both rows\ncleared',
        color=GREEN,
        ha='center',
        weight='bold',
        size=11,
    )
    chart.text(11.65, 1.92, 'Lip', color=BLUE, ha='left', size=11)
    chart.text(9.35, -0.41, 'Central row', color=ORANGE, ha='center', size=10)
    chart.grid(axis='y', lw=0.6, color='#d4dfe6')
    chart.set_axisbelow(True)
    chart.tick_params(colors=INK, labelsize=9, length=3)
    for spine in chart.spines.values():
        spine.set_color('#8595a5')
    fig.text(
        0.063,
        0.052,
        'Orange crosses mark barriers. The green line reaches MOU-3.',
        size=10,
        color=INK,
    )
    fig.text(
        0.576,
        0.052,
        f'Access requires a tilt strictly between {degrees_lo:.3f}° and {degrees_hi:.3f}° (rounded).',
        size=10,
        color=GREEN,
    )
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new file for the plot')
    _draw().savefig(args.output)
