"""Plot measured portal areas at two scales without interpolating between cuts."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from matplotlib.figure import Figure

from devtools.benchlab import arm_area_reference as ref
from devtools.benchlab.asymmetric_chamber import _read

INK = '#17354b'
NARROW = '#a23c14'
OPEN = '#00675d'
READBACK = 'e441b3348aecee96b301ea1c69262769858b148eeb9df8ae479b2c9e59cf8d2e'


def draw() -> Figure:
    """Show the shared local minimum and the split at the next window."""
    data = _read(ref.CASE / 'arm_area_readback_v1.json.gz', READBACK)
    profiles = {}
    for name, case in data['cases'].items():
        points = case['results']['python']['stations']
        if points != case['results']['rust']['stations']:
            raise ValueError('The chart requires matching backend measurements')
        profiles[name] = {
            float(F(x) * 10): float(sum(map(F, row['area_nm2'])) * 50)
            for x, row in points.items()
        }
    a, b = profiles['contracting'], profiles['reopening']
    if a.keys() != b.keys() or {x for x in a if a[x] != b[x]} != {15}:
        raise ValueError('Expected the arms to differ only at 15 Å')

    fig = Figure(figsize=(10.8, 4.5), layout='constrained')
    local, wide = fig.subplots(1, 2)
    for ax, heading in (
        (local, 'Within the same window'),
        (wide, 'Across three windows'),
    ):
        ax.set_title(heading, loc='left', color=INK, weight='bold', pad=12)
        ax.set_xlabel('Distance from the core (Å)', color=INK, labelpad=8)
        ax.set_ylabel('Free area (Å²)', color=INK)
        ax.tick_params(colors=INK, length=0, pad=6)
        ax.spines[:].set_visible(False)
        ax.grid(axis='y', color='#d9e2e8', linewidth=0.8)
        ax.set_axisbelow(True)
    xs = sorted(x for x in a if 10 < x < 15)
    local.plot(xs, [a[t] for t in xs], 'o', color=INK, ms=8)
    local.set_xticks(xs[::2], [f'{x:g}' for x in xs[::2]])
    local.set_ylim(0.41, 0.81)
    local.text(12.5, 0.73, 'Both arms', ha='center', color=INK)
    local.text(12.5, 0.436, f'{a[12.5]:.3f} Å²', ha='center', color=INK)
    wide.plot([10, 12.5], [a[10], a[12.5]], 'o', color=INK, ms=8)
    wide.set_xticks([10, 12.5, 15], ['10', '12.5', '15'])
    wide.set(xlim=(9.65, 15.35), ylim=(-0.03, 2.03))
    wide.set_yticks([0, 0.5, 1, 1.5, 2])
    wide.plot([15], [a[15]], 'v', color=NARROW, ms=10)
    wide.plot([15], [b[15]], '^', color=OPEN, ms=10)
    for y, label, color in (
        (a[15], 'Contracting', NARROW),
        (b[15], 'Reopening', OPEN),
    ):
        wide.text(14.72, y, label, ha='right', va='center', color=color, weight='bold')
    wide.text(12.5, 0.61, f'{a[12.5]:.3f} Å²', ha='center', color=INK)
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new file for the plot')
    draw().savefig(args.output, dpi=144)
