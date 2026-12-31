"""Group captured probe-center aperture patches by exact hull support."""

from collections.abc import Iterable, Mapping, Sequence
from fractions import Fraction

from .core.probe_regions import _cap, cross, dot, sub
from .core.section_partition import integer_plane, opposite

Point = tuple[Fraction, Fraction, Fraction]


def supporting_charts(
    centers: Mapping[int, Sequence],
    patches: Iterable[dict],
) -> list[dict]:
    """Read coplanar charts from the patches of one captured opening."""
    xyz: dict[int, Point] = {
        i: (Fraction(x), Fraction(y), Fraction(z)) for i, (x, y, z) in centers.items()
    }
    groups: dict[tuple, dict] = {}
    for patch in patches:
        a, b, c = (xyz[i] for i in patch['atom_indices'])
        normal = cross(sub(b, a), sub(c, a))
        if not any(normal):
            raise ValueError('An opening chart needs a positive-area carrier')
        plane = integer_plane(normal, dot(normal, a))
        if next(n for n in plane[0] if n) < 0:
            plane = opposite(plane)
        row = groups.get(plane)
        if row is None:
            n, b = plane
            signed = {i: dot(n, p) - b for i, p in xyz.items()}
            if min(signed.values()) < 0 < max(signed.values()):
                raise ValueError('An opening carrier needs a hull supporting plane')
            if max(signed.values()) > 0:
                n, b = opposite(plane)
            polygon = _cap({xyz[i] for i, side in signed.items() if side == 0}, n)
            if len(polygon) < 3:
                raise ValueError('An opening chart needs a positive-area hull face')
            row = dict(
                normal=n, offset_nm=Fraction(b), polygon_nm=list(polygon), patch_ids=[]
            )
            groups[plane] = row
        row['patch_ids'].append(patch['id'])
    for row in groups.values():
        row['patch_ids'].sort()
    return sorted(groups.values(), key=lambda row: (row['normal'], row['offset_nm']))
