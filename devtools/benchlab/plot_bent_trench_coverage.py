"""Draw the opening and the spatial bands used in the coverage comparison."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_width as trench

COLORS = ('#9d4a72', '#218374', '#d8a354', '#d3dae2')
LABELS = ('Cleft band only', 'Groove band only', 'Both bands', 'Outside both')


def _aperture(ax, data):
    model = trench.fixture()
    lower, upper = (
        np.asarray(p[:2], dtype=float) * 10
        for p in (model.domain.lower, model.domain.upper)
    )
    x, y = (np.linspace(lo, hi, 481) for lo, hi in zip(lower, upper, strict=True))
    xx, yy = np.meshgrid(x, y)
    roof = [a.center[:2] for a in model.atoms if a.center[2] == trench.TOP]
    distance2 = np.full_like(xx, np.inf)
    for a, b in 10 * np.asarray(roof, dtype=float):
        np.minimum(distance2, (xx - a) ** 2 + (yy - b) ** 2, out=distance2)
    free = distance2 > float(trench.H * 10) ** 2
    (x0, x1), (y0, y1) = [[float(10 * F(v)) for v in b] for b in data['bands_nm']]
    a, b = (x0 <= xx) & (xx <= x1), (y0 <= yy) & (yy <= y1)
    zones = np.where(free, np.select((a & b, a, b), (2, 0, 1), default=3), 4)
    ax.imshow(
        zones,
        origin='lower',
        interpolation='nearest',
        extent=(*x[[0, -1]], *y[[0, -1]]),
        cmap=ListedColormap((*COLORS, '#eef0f3')),
        vmin=-0.5,
        vmax=4.5,
    )
    for value in (x0, x1):
        ax.axvline(value, color='#475569', ls=':', lw=1)
    for value in (y0, y1):
        ax.axhline(value, color='#475569', ls=':', lw=1)
    ax.set(xlabel='x (Å)', ylabel='y (Å)', title='Accessible opening')


def _bars(ax, data):
    for i, metric in enumerate(('opening_nm2', 'volume_nm3')):
        bands = data['reference'][metric]['measures']
        middle = [sum(map(F, bands[k])) / 2 for k in coverage.KINDS]
        total, previous = sum(middle), 0.0
        for k, (value, color) in enumerate(zip(middle, COLORS, strict=True)):
            percent = float(value / total) * 100
            ax.barh(i, percent, left=previous, color=color, height=0.48)
            ax.text(
                previous + percent / 2,
                i,
                f'{percent:.1f}',
                ha='center',
                va='center',
                color='white' if k < 2 else '#253246',
            )
            previous += percent
    ax.set(
        yticks=[0, 1],
        yticklabels=['Opening', 'Volume'],
        xlim=(0, 100),
        ylim=(1.65, -0.65),
        xlabel='Share of accessible space (%)',
        title='Allocation by projected band',
    )
    ax.tick_params(axis='y', length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def plot(source: Path, output: Path) -> None:
    """Render a sampled aperture map and bars from the independent bounds."""
    with gzip.open(source, 'rt') as handle:
        data = json.load(handle)
    if data['course_sha256'] != coverage.COURSE:
        raise ValueError('Unexpected course in coverage receipt')
    fig, (aperture, bands) = plt.subplots(
        1, 2, figsize=(10, 4), layout='constrained', width_ratios=(1, 1.6)
    )
    _aperture(aperture, data)
    _bars(bands, data)
    fig.legend(
        handles=[
            Patch(facecolor=color, label=label)
            for color, label in zip(COLORS, LABELS, strict=True)
        ],
        loc='outside lower center',
        ncol=4,
        frameon=False,
    )
    fig.savefig(output, dpi=165)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    plot(args.source, args.output)
