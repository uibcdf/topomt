"""Render the supplied detour and three inferred-course measurements."""

import argparse
import gzip
import json
from fractions import Fraction
from math import sqrt
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle

from devtools.benchlab.bent_trench_width import TOP, H, fixture

COLORS = {'cleft_candidate': '#963d66', 'groove_candidate': '#13766e'}


def _xy(p):
    return float(10 * Fraction(p[0])), float(10 * Fraction(p[1]))


def _plot(ax, path, **kwargs):
    ax.plot(*zip(*map(_xy, path), strict=True), **kwargs)


def _background(ax, model):
    x0, y0 = _xy(model.domain.lower)
    x1, y1 = _xy(model.domain.upper)
    disks = [
        Circle(_xy(a.center), sqrt(15) / 4 * float(10 * H))
        for a in model.atoms
        if a.center[2] == TOP
    ]
    ax.add_collection(PatchCollection(disks, color='#e2e7ed', linewidth=0))
    ax.set(xlim=(x0, x1), ylim=(y0, y1), aspect='equal')
    ax.set_xticks([-20, -10, 0])
    ax.set_yticks([0, 10, 20])


def _plot_runs(ax, record):
    spans = record['spans']
    next_span = 0
    for run in record['runs']:
        start = next(
            i
            for i in range(next_span, len(spans))
            if spans[i]['start_nm'] == run['start_nm']
            and spans[i]['shape'] == run['shape']
        )
        stop = next(
            i for i in range(start, len(spans)) if spans[i]['stop_nm'] == run['stop_nm']
        )
        path = [run['start_nm'], *(s['stop_nm'] for s in spans[start : stop + 1])]
        _plot(ax, path, color=COLORS[run['shape']], linewidth=3)
        next_span = stop + 1


def plot(source: Path, output: Path) -> None:
    """Draw an equal-scale top view from the grid and archived evidence."""
    with gzip.open(source, 'rt') as handle:
        evidence = json.load(handle)
    model = fixture()
    if evidence['reference']['model_sha256'] != model.digest:
        raise ValueError('Unexpected lattice in the archived result')
    fig, axes = plt.subplots(2, 2, figsize=(8, 7), layout='constrained')
    for ax in axes.flat:
        _background(ax, model)
    ax = axes[0, 0]
    ax.set_title('Supplied controls', loc='left')
    route = [[-6 * H, 0], [0, 0], [0, 6 * H]]
    _plot(ax, [route[0], route[-1]], color='#a55026', linestyle='--')
    _plot(ax, route, color='#353f51', linewidth=1.5)
    for strip in evidence['reference']['strips'].values():
        _plot(ax, strip['path_nm'], color=COLORS[strip['shape']], linewidth=3)
    for ax, (scale, record) in zip(
        axes.flat[1:], evidence['scales'].items(), strict=True
    ):
        unit = 'radius' if scale == '1' else 'radii'
        ax.set_title(f'±{scale} probe {unit}', loc='left')
        _plot(ax, evidence['original']['path_nm'], color='#88919d', linewidth=1.5)
        _plot_runs(ax, record)
    for ax in axes[1]:
        ax.set_xlabel('x (Å)')
    fig.supylabel('y (Å)')
    fig.legend(
        handles=[
            Line2D([0], [0], color=COLORS['cleft_candidate'], lw=3, label='Cleft-like'),
            Line2D(
                [0], [0], color=COLORS['groove_candidate'], lw=3, label='Groove-like'
            ),
            Line2D([0], [0], color='#a55026', ls='--', label='Blocked chord'),
        ],
        loc='outside lower center',
        ncol=3,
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
