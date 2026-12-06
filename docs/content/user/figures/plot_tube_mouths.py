"""Draw the public channel and mouth supports on the bundled tube coordinates."""

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

import topomt as tpm
from topomt import pyunitwizard as puw


def main() -> None:
    """Save a side view and terminal views from the same shared-face query."""
    tube = tpm.demo['synthetic']['thin_tube_r35.pdb']
    topo = tpm.get_topography(
        str(tube),
        method='dfnd',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        workers=1,
    )
    coords = puw.get_value(topo.input_context.coordinates, to_unit='angstroms')
    (channel,) = topo.get_features(by='type', value='channel')
    mouths = sorted(
        topo.children_of(channel.feature_id),
        key=lambda mouth: np.mean(coords[mouth.atom_indices, 2]),
    )
    left, right = mouths
    mpl.rcParams.update({'svg.fonttype': 'none', 'svg.hashsalt': 'topomt-tube-mouths'})
    fig, axes = plt.subplots(
        1,
        3,
        figsize=(9, 3.15),
        width_ratios=(1, 2.45, 1),
        layout='constrained',
    )
    side = axes[1]
    side.scatter(coords[:, 2], coords[:, 0], s=27, color='#aebbc1', linewidth=0)
    side.set(
        xlabel='Axial position z (Å)', ylabel='x (Å)', title='Channel in side view'
    )
    for end, mouth, color, marker in zip(
        (axes[0], axes[2]),
        (left, right),
        ('#007b89', '#ae4b19'),
        ('o', 's'),
        strict=True,
    ):
        ids = mouth.atom_indices
        position = np.mean(coords[ids, 2])
        ring = coords[abs(coords[:, 2] - position) < 1]
        end.scatter(ring[:, 0], ring[:, 1], s=33, color='#aebbc1', linewidth=0)
        end.scatter(coords[ids, 0], coords[ids, 1], s=49, color=color, marker=marker)
        side.scatter(coords[ids, 2], coords[ids, 0], s=41, color=color, marker=marker)
        end.set(xlim=(-4.3, 4.3), ylim=(-4.3, 4.3), xlabel='x (Å)', ylabel='y (Å)')
        end.set_title(f'{mouth.feature_id}\nterminal ring', color=color)
    for ax in axes:
        ax.set_aspect('equal', adjustable='box')
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(labelsize=8)
    output = Path(__file__).with_name('tube_mouths.svg')
    fig.savefig(output, metadata={'Date': None})
    # Matplotlib leaves spaces at line ends in SVG path data.
    lines = output.read_text().splitlines()
    output.write_text('\n'.join(line.rstrip() for line in lines) + '\n')
    plt.close(fig)


if __name__ == '__main__':
    main()
