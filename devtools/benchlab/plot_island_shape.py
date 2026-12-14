"""Plot sections through two measured centroids and certified free positions."""

import gzip
import json
from fractions import Fraction as F

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch, Polygon

from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.reference_validator.hull_model import HullLimits

CASE = 'void_with_island'


def _section(model, centroid, anchor):
    """Intersect the checked hull with the vertical plane containing both marks."""
    along = anchor - centroid
    along[2] = 0
    along /= np.linalg.norm(along)
    axes = np.array([along, [0, 0, 1]])
    # Start beyond every center. The intersection of the supporting
    # half-planes gives the outline. Floating arithmetic is for display only.
    polygon = np.array([[-30.0, -30.0], [30.0, -30.0], [30.0, 30.0], [-30.0, 30.0]])
    for *normal, rhs in model.domain.planes:
        n = np.array(normal, dtype=float)
        offsets = (centroid + polygon @ axes) @ n - 10 * rhs
        clipped = []
        for i, d in enumerate(offsets):
            before = offsets[i - 1]
            if (before > 0) != (d > 0):
                t = before / (before - d)
                clipped.append(polygon[i - 1] + t * (polygon[i] - polygon[i - 1]))
            if d <= 0:
                clipped.append(polygon[i])
        polygon = np.array(clipped)
    return axes, polygon


def _panel(ax, profile, receipt):
    probe = profile['probe_angstroms']
    tag = str(probe).replace('.', '_')
    path = catalog.STUDIES / CASE / f'shape_{CASE}_{tag}_v1.json.gz'
    archive = json.loads(gzip.decompress(path.read_bytes()))
    row = archive['results']['profiles'][str(probe)]
    model = catalog_hull_model(
        catalog.PDBS[CASE],
        receipt,
        profile,
        hull_limits=HullLimits(max_triangular_facets=244),
    )
    if row['model_sha256'] != model.digest:
        raise ValueError('Different island model')
    (part,) = row['components'].values()
    centroid = np.array(
        [float(sum(map(F, pair))) * 5 for pair in part['shape']['center_nm']]
    )
    anchor = np.array([10 * float(F(s)) for s in part['witness']['point_nm']])
    axes, polygon = _section(model, centroid, anchor)
    outline = Polygon(polygon, facecolor='#69c8be', edgecolor='none')
    ax.add_patch(outline)
    for atom in model.atoms:
        offset = np.asarray(atom.center, dtype=float) * 10 - centroid
        xy = axes @ offset
        distance = np.linalg.norm(offset - xy @ axes)
        radius = float(atom.radius + model.probe) * 10
        if distance < radius:
            disk = Circle(xy, np.sqrt(radius**2 - distance**2), color='#dfe5ee', lw=0)
            disk.set_clip_path(outline)
            ax.add_patch(disk)
    ax.add_patch(Polygon(polygon, fill=False, edgecolor='#6d8099', lw=1))
    ax.plot(0, 0, 'X', color='#be471c', ms=10, mec='white', mew=1)
    ax.plot(
        *(axes @ (anchor - centroid)), 'o', color='#123659', ms=8, mec='white', mew=1.3
    )
    ax.set(
        xlim=(-12, 12),
        ylim=(-12, 12),
        aspect='equal',
        xticks=[-10, -5, 0, 5, 10],
        yticks=[-10, -5, 0, 5, 10],
    )
    ax.set_title(f'Probe radius {probe} Å', color='#123659', fontweight='bold')
    ax.tick_params(length=0, colors='#4c6475')
    ax.spines[:].set_visible(False)


def main() -> None:
    """Render two different vertical sections in local coordinates in Å."""
    receipt = catalog.read_reference(CASE)
    fig, plots = plt.subplots(1, 2, figsize=(9, 5.5))
    for ax, profile in zip(plots, receipt['profiles'], strict=True):
        _panel(ax, profile, receipt)
    plots[0].set_ylabel('Height above centroid (Å)')
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.2, top=0.9, wspace=0.09)
    fig.supxlabel('Horizontal displacement from centroid (Å)', y=0.117, fontsize=11)
    fig.legend(
        handles=[
            Patch(color='#69c8be', label='Allowed center'),
            Patch(color='#dfe5ee', label='Excluded'),
            Line2D(
                [],
                [],
                marker='X',
                linestyle='',
                color='#be471c',
                label='Centroid',
                ms=9,
            ),
            Line2D(
                [],
                [],
                marker='o',
                linestyle='',
                color='#123659',
                label='Free witness',
                ms=7,
            ),
        ],
        loc='lower center',
        bbox_to_anchor=(0.5, 0.015),
        ncol=4,
        frameon=False,
    )
    fig.savefig(catalog.STUDIES / CASE / 'centroid_sections.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    main()
