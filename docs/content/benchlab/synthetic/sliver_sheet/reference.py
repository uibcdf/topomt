"""Exact bounds for the free regions and hull openings of the argon sheet."""

from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

PDB = Path(__file__).resolve().parents[5] / 'topomt/data/synthetic/sliver_sheet.pdb'
PDB_SHA256 = 'aab6d73549a262d7f8b65efc274519cd630da3572d6e81234fa77f75d25ac684'
ATOM_RADIUS_NM = Fraction('0.188')


@dataclass(frozen=True)
class SheetReference:
    """Locate the certified components by grid rectangle in sheet coordinates."""

    xs: tuple[Fraction, ...]
    ys: tuple[Fraction, ...]
    regions: frozenset[tuple[int, int]]

    @property
    def openings(self) -> int:
        """Count the upper and lower hull patches of all free rectangles."""
        return 2 * len(self.regions)

    def region_at(self, xyz: tuple[Fraction, Fraction, Fraction]) -> tuple[int, int]:
        """Give the region of a verified free point within the center hull."""
        x, y, _ = xyz
        i = bisect_left(self.xs, x) - 1
        j = bisect_left(self.ys, y) - 1
        if (i, j) not in self.regions or not (
            x < self.xs[i + 1] and y < self.ys[j + 1]
        ):
            raise ValueError('Free point lies outside the certified rectangles')
        return i, j


def read_centers_nm() -> tuple[tuple[Fraction, Fraction, Fraction], ...]:
    """Read the exact decimal PDB centers as rational nanometers."""
    raw = PDB.read_bytes()
    if sha256(raw).hexdigest() != PDB_SHA256:
        raise ValueError('The sliver sheet PDB differs from the frozen input')
    rows = [row for row in raw.decode().splitlines() if row.startswith('HETATM')]
    if len(rows) != 36 or any(row[76:78].strip() != 'AR' for row in rows):
        raise ValueError('Expected 36 argon atoms in the frozen PDB')
    return tuple(
        (
            Fraction(row[30:38]) / 10,
            Fraction(row[38:46]) / 10,
            Fraction(row[46:54]) / 10,
        )
        for row in rows
    )


def certify(
    centers: tuple[tuple[Fraction, Fraction, Fraction], ...],
    atom_radius_nm: Fraction,
    probe_nm: Fraction,
) -> SheetReference:
    """Prove exclusion or one free passage per rectangle of this grid."""
    sites = {(x, y): z for x, y, z in centers}
    xs, ys, zs = (tuple(sorted(set(axis))) for axis in zip(*centers, strict=True))
    if (
        len(xs) != 6
        or len(ys) != 6
        or len(sites) != len(centers)
        or set(sites) != set(product(xs, ys))
    ):
        raise ValueError('Expected one center at each site of the 6-by-6 lattice')
    x0, x1 = xs[:2]
    y0, y1 = ys[:2]
    if sites[x0, y0] + sites[x1, y1] == sites[x0, y1] + sites[x1, y0]:
        raise ValueError('The first rectangle does not certify a solid center hull')

    half_gaps = [(b - a) / 2 for axis in (xs, ys) for a, b in zip(axis, axis[1:])]
    low, high = min(half_gaps), max(half_gaps)
    height = zs[-1] - zs[0]
    radius2 = (atom_radius_nm + probe_nm) ** 2

    # The nearest lattice point covers the whole bounding box at the large probe.
    if 2 * high**2 + height**2 < radius2:
        return SheetReference(xs, ys, frozenset())

    # Every vertical grid plane is covered, including the projection boundary.
    if high**2 + height**2 >= radius2:
        raise ValueError('The separator planes are not certified covered')
    disk = Fraction('0.025')
    # Outside this disk the corner in the same quadrant covers the ray up to
    # the rectangle boundary. Both horizontal gaps shrink beyond the disk rim.
    if disk >= low or 2 * high**2 + disk**2 - 2 * disk * low + height**2 >= radius2:
        raise ValueError(
            'The free centers are not certified to lie in the central disk'
        )

    # The vertical line at the rectangle center is free. For a chord from
    # that line to another free point, a sphere that meets the chord's line
    # projects its center onto the line at least sqrt(gap2) from the start.
    # The chord is shorter, so its closest point is one of its free ends.
    gap2 = 2 * low**2 - radius2
    if disk**2 + height**2 >= gap2:
        raise ValueError('Visibility from the center of each region is unresolved')

    # Along any radial line in this disk the concave roof and convex floor
    # have slopes bounded by height / (low - disk). A sphere that could touch
    # either surface has a horizontal projection of at least gap2 / (2*disk)
    # along that line. Its squared distance decreases toward the disk rim,
    # so every free surface point can reach the vertical line on its own side.
    if gap2 / (2 * disk) <= disk + height**2 / (low - disk):
        raise ValueError('Visibility on the upper and lower hull is unresolved')
    regions = frozenset(product(range(len(xs) - 1), range(len(ys) - 1)))
    return SheetReference(xs, ys, regions)
