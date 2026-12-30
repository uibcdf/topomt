"""Draw the traversed portals in the original and refined bent-trench layouts."""

import argparse
import gzip
import json
from itertools import pairwise
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab.plot_bent_trench_width import COLORS, _background, _plot, _xy


def _read(source: Path) -> dict:
    with gzip.open(source, 'rt') as stream:
        data = json.load(stream)
    if data['coverage_sha256'] != sections.COVERAGE:
        raise ValueError('Unexpected coverage dataset in the section record')
    return data


def plot(coarse: Path, refined: Path, output: Path) -> None:
    """Show the same observed routes with their witnessed plane crossings."""
    first, second = _read(coarse), _read(refined)
    if first['refined'] or not second['refined']:
        raise ValueError('Expected the four-plane and six-plane cases in that order')
    fig, axes = plt.subplots(1, 2, figsize=(8.5, 5.2), layout='constrained')
    model = trench.fixture()
    original = set(map(coverage.axis_plane, first['planes']))
    for ax, name, data in zip(
        axes, ('Four planes', 'Six planes'), (first, second), strict=True
    ):
        _background(ax, model)
        ax.set_title(name, loc='left')
        for axis, offset in map(coverage.axis_plane, data['planes']):
            new = (axis, offset) not in original
            draw = ax.axhline if axis else ax.axvline
            draw(
                float(10 * offset),
                color='#9e512a' if new else '#687080',
                linestyle='--' if new else ':',
                linewidth=1,
            )
        for label, chain in data['chains'].items():
            rows = chain['intervals']
            path = [rows[0]['from_nm'], *(r['to_nm'] for r in rows)]
            _plot(ax, path, color=COLORS[f'{label}_candidate'], linewidth=3)
            for a, b in pairwise(rows):
                if a['part'] != b['part']:
                    x, y = _xy(a['to_nm'])
                    ax.plot(
                        x, y, marker='o', ms=5.5, mfc='white', mec='#263244', mew=1.3
                    )
        ax.set_xlabel('x (Å)')
    axes[0].set_ylabel('y (Å)')
    fig.legend(
        handles=[
            Line2D([0], [0], color=COLORS['cleft_candidate'], lw=3, label='Cleft run'),
            Line2D(
                [0], [0], color=COLORS['groove_candidate'], lw=3, label='Groove run'
            ),
            Line2D([0], [0], color='#9e512a', ls='--', label='Added cuts'),
            Line2D(
                [0],
                [0],
                marker='o',
                mfc='white',
                mec='#263244',
                linestyle='none',
                label='Witnessed crossing',
            ),
        ],
        loc='outside lower center',
        ncol=4,
        frameon=False,
    )
    fig.savefig(output, dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coarse', type=Path)
    parser.add_argument('refined', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    plot(args.coarse, args.refined, args.output)
