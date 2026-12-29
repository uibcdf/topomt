"""Plot original footprints and separate contributions to probe-center volume."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.patches import Circle, Patch, Rectangle

from devtools.benchlab import strip_coverage_reference as ref
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.strip_coverage_replay import REFERENCE

INK = '#163048'
CORE = '#156565'
SIDES = '#88ccd1'
ENDS = '#f3b559'


def _opening(ax, name, cut):
    model, bank, _ = controls.fixture(name)
    if model.digest != cut['model_sha256']:
        raise ValueError('The displayed opening needs the original probe')
    x = 10 * float(ref.P) * (2 if name == 'compact' else 6)
    y = 10 * float(ref.P) * bank
    half = 10 * float(F(cut['half_lengths_nm'][0]))
    core = (
        10
        * float(F(cut['opening_nm2']['original']['core']))
        / (4 * float(F(cut['half_lengths_nm'][0])))
    )
    for a, b, color in ((x, y, ENDS), (half, y, SIDES), (half, core, CORE)):
        ax.add_patch(Rectangle((-a, -b), 2 * a, 2 * b, color=color, linewidth=0))
    # The roof layer is always nearer than any site in the same column.
    # Across the central cut the floor cannot reach this plane.
    for atom in model.atoms:
        u, v, w = atom.center
        if w == 5 * ref.P:
            ax.add_patch(
                Circle(
                    (float(10 * u), float(10 * v)),
                    float(10 * (atom.radius + model.probe)),
                    facecolor='white',
                    linewidth=0,
                )
            )
    ax.set(xlim=(-17, 17), ylim=(-7, 7), aspect='equal')
    ax.axis('off')


def _middle(interval):
    return float(50 * sum(map(F, interval)))


def _bars(ax, cut):
    values = [cut['volume_nm3'][name] for name in ('original', 'extended')]
    core = [_middle(r['core_fraction']) for r in values]
    span = [_middle(r['slab_fraction']) for r in values]
    ax.barh([1, 0], core, color=CORE, height=0.59)
    ax.barh(
        [1, 0],
        [s - c for c, s in zip(core, span, strict=True)],
        left=core,
        color=SIDES,
        height=0.59,
    )
    ax.barh([1, 0], [100 - s for s in span], left=span, color=ENDS, height=0.59)
    for y, c, s in zip((1, 0), core, span, strict=True):
        ax.text(
            2, y, f'{c:.1f}%', va='center', fontsize=11, color='white', weight='bold'
        )
        ax.text(103, y, f'{s:.1f}%', va='center', fontsize=11, color=INK, weight='bold')
    ax.set(
        xlim=(0, 122),
        ylim=(-0.7, 1.7),
        yticks=(1, 0),
        yticklabels=('Original', 'Extended'),
        xticks=[],
    )
    ax.tick_params(axis='y', length=0, colors=INK, labelsize=11, pad=9)
    for spine in ax.spines.values():
        spine.set_visible(False)


def draw() -> Figure:
    """Read the certified intervals and draw each roof at a common scale."""
    cases = _read(ref.ROOT / 'strip_coverage_reference_v1.json.gz', REFERENCE)['cases']
    fig = Figure(figsize=(11.6, 6.5), facecolor='white')
    grid = fig.subplots(3, 2, gridspec_kw={'width_ratios': (1, 1.35)})
    fig.subplots_adjust(
        left=0.143, right=0.985, top=0.80, bottom=0.12, wspace=0.30, hspace=0.13
    )
    titles = ('Wide cut', 'Narrow cut', 'Compact well')
    for name, title, (plan, bars) in zip(ref.CASES, titles, grid, strict=True):
        row = cases[name][0]
        _opening(plan, name, row)
        _bars(bars, row)
        p = bars.get_position()
        fig.text(
            0.009,
            (p.y0 + p.y1) / 2,
            title,
            color=INK,
            weight='bold',
            va='center',
            fontsize=11,
        )
    fig.text(
        0.009,
        0.93,
        'How much of the cut does the strip cover?',
        fontsize=18,
        color=INK,
        weight='bold',
    )
    fig.text(0.97, 0.93, 'Probe radius  1.4 Å', color=INK, fontsize=12, ha='right')
    for x, label in (
        (0.155, 'Opening with original strip'),
        (0.565, 'Share of center volume'),
        (0.91, 'In span'),
    ):
        fig.text(x, 0.839, label, color=INK, fontsize=11, weight='bold')
    ax = grid[2, 0]
    ax.plot([-15, -10], [-4, -4], lw=2, color=INK)
    ax.text(-12.5, -3, '5 Å', color=INK, fontsize=10, ha='center')
    fig.legend(
        handles=[
            Patch(facecolor=c, label=t)
            for c, t in (
                (CORE, 'Certified rectangular core'),
                (SIDES, 'Remaining space in span'),
                (ENDS, 'Beyond both planes'),
            )
        ],
        loc='lower center',
        ncols=3,
        frameon=False,
        labelcolor=INK,
        fontsize=11,
        bbox_to_anchor=(0.50, 0.009),
    )
    return fig


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    draw().savefig(args.output, dpi=160)
