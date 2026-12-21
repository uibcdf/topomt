"""Render the checked Y trajectories and location controls from BenchLab."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path

import matplotlib

from devtools.benchlab.junction_reference import LAB, Y, input_profile

matplotlib.use('Agg')

from matplotlib import pyplot as plt  # noqa: E402


def _read(path):
    return json.loads(gzip.decompress(path.read_bytes()))['results']


def _angstrom(p):
    return [10 * float(F(x)) for x in p]


def draw(study: Path, output: Path) -> None:
    """Project the archived three-dimensional Y at 2.35 Å onto x and y."""
    row = _read(study)
    old = _read(LAB / Y / 'terminal_incidence_v1.json.gz')['235']['core_witness_check']
    (hop,) = old['witnesses_nm'].values()
    fits = row['prediction']['fits']
    routes = [
        [_angstrom(p) for p in r['points_nm']] for r in fits['deep']['routes'].values()
    ]
    origin = _angstrom(row['independent']['reference_point_nm'])
    estimate = [_angstrom(fits[k]['center_nm']) for k in ('shallow', 'deep')]
    atoms = [_angstrom(p.center) for p in input_profile(Y)[0].atoms]

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.5), layout='constrained')
    for ax in axes:
        atom_x, atom_y, _ = zip(*atoms, strict=True)
        ax.scatter(atom_x, atom_y, s=12, color='#bcc6cc', alpha=0.65)
        for path in routes:
            x, y, _ = zip(*path, strict=True)
            ax.plot(x, y, color='#287a98', marker='o', markersize=3.2, linewidth=1.5)
        ax.scatter(
            *origin[:2], c='#1d1c23', marker='+', linewidths=1.4, s=115, zorder=5
        )
        ax.scatter(*estimate[0][:2], c='#e29a24', marker='D', s=40, zorder=5)
        ax.scatter(
            *estimate[1][:2],
            facecolors='none',
            edgecolors='#137961',
            marker='o',
            linewidths=1.6,
            s=78,
            zorder=6,
        )
        ax.scatter(
            *_angstrom(hop)[:2], c='#9c4476', marker='x', linewidths=1.5, s=75, zorder=5
        )
        ax.set_aspect('equal', adjustable='box')
        ax.grid(alpha=0.16)
        ax.set_xlabel('x (Å)')
    axes[0].set(
        ylabel='y (Å)',
        title='Checked approaches from the three mouths',
        xlim=(-13, 13),
        ylim=(-4.8, 13),
    )
    axes[1].set(title='Positions near the junction', xlim=(-5.3, 4.1), ylim=(-3.3, 4.9))
    for p, label, offset in (
        (origin, 'Construction origin', (9, -20)),
        (estimate[0], 'Shallow fit', (10, 9)),
        (estimate[1], 'Deep fit', (8, -3)),
        (_angstrom(hop), 'Graph witness', (9, 5)),
    ):
        axes[1].annotate(
            label, p[:2], xytext=offset, textcoords='offset points', fontsize=8.5
        )
    fig.savefig(output, dpi=170)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    draw(args.study, args.output)
