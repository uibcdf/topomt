"""Integrate equilibrium volume on disjoint single-region tetrahedral supports."""

from fractions import Fraction
from itertools import combinations

from devtools.benchlab.probe_access_volumes import _clip, _domain, _faces_and_volume
from devtools.reference_validator.model import Box, Model, Tetrahedron
from devtools.reference_validator.power_contracts import _box_planes
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.edge_volume import triangle_flux
from devtools.reference_validator.verify.geometry import _squared, contains, volume
from topomt._ackredit import attributed
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.probe_regions import ProbeAtlas


def _box(faces):
    vertices = {p for f in faces for p in f}
    axes = [[Fraction(p[j], p[3]) for p in vertices] for j in range(3)]
    return [(min(axis), max(axis)) for axis in axes]


def _can_overlap(left, right):
    return all(
        min(a[1], b[1]) > max(a[0], b[0]) for a, b in zip(left, right, strict=True)
    )


def _integral(raw, scale, atom, probe):
    faces, geometric = _faces_and_volume(raw, scale)
    free = _exact(0)
    for face in faces:
        for i in range(1, len(face) - 1):
            triangle = (face[0], face[i], face[i + 1])
            for bits in (128, 256, 512):
                try:
                    free += triangle_flux(
                        atom.center, atom.radius + probe, triangle, bits
                    )
                    break
                except ArithmeticError:
                    if bits == 512:
                        raise
    return geometric, free.clip(Fraction(), geometric)


def _supports(model, atlas, carriers, section):
    index = {a.source_id: i for i, a in enumerate(model.atoms)}
    supports: dict[int, tuple] = {}
    section_planes = (
        [(p[:3], p[3] * atlas.scale) for p in _box_planes(section)] if section else []
    )
    for region, ids in carriers.items():
        corners = tuple(model.atoms[index[i]].center for i in ids)
        tet = Tetrahedron(corners)
        if not all(contains(model.domain, p) for p in corners):
            raise ValueError('Carrier extends outside the model domain')
        offsets = tuple(index[i] for i in ids)
        planes = list(atlas.planes(offsets).values())
        faces = list(combinations((homogeneous(atlas.xyz[i]) for i in offsets), 3))
        box = _box(faces)
        for other_box, other_planes, _ in supports.values():
            if _can_overlap(other_box, box):
                _, intersection = _faces_and_volume(
                    _clip(faces, other_planes), atlas.scale
                )
                if intersection:
                    raise ValueError('Carrier interiors overlap')
        geometric = volume(tet)
        if section_planes:
            _, geometric = _faces_and_volume(_clip(faces, section_planes), atlas.scale)
        supports[region] = box, planes, geometric
    return supports


def _clipped_power_cells(atlas, hull):
    """Yield each source site's power cell clipped to the specified finite hull."""
    for i in atlas.sites:
        others = sorted(
            (j for j in atlas.sites if j != i),
            key=lambda j: _squared(atlas.xyz[i], atlas.xyz[j]),
        )
        yield i, _clip(hull, (atlas.bisector(i, j) for j in others))


# The BenchLab integral uses rational predicates and analytic interval
# primitives. The public geometry route has its own NumPy bibliography.
@attributed('geometry', route='benchlab', retain=False)
def free_volume_partition(
    model: Model, carriers: dict[int, tuple], *, section: Box | None = None
) -> tuple[_Interval, dict[int, _Interval]]:
    """Bound hard-probe volumes on disjoint carriers in a common spatial section.

    Parameters
    ----------
    model
        All fixed source atoms, radii, probe and bounded domain in nm.
    carriers
        Four source atom IDs per region. The caller must establish single
        region ownership within each carrier before assigning its volume.
    section
        Optional closed box in nm intersected with the model domain and every
        carrier. A carrier meeting the box only on its boundary has zero volume.

    Returns
    -------
    tuple
        Whole-section and per-region outward intervals in nm³.

    Raises
    ------
    ValueError, ArithmeticError
        Overlap, failure to cover the full accessible domain, an incompatible
        partition or a bound outside the study's precision budget.
    """
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    return _carrier_volumes(model, atlas, carriers, section)


def _carrier_volumes(model, atlas, carriers, section):
    """Integrate distinct tetrahedra before any assignment to regional nodes."""
    supports = _supports(model, atlas, carriers, section)
    hull = _domain(model, atlas.scale, section)
    expected_geometry = (
        volume(model.domain)
        if section is None
        else _faces_and_volume(hull, atlas.scale)[1]
    )
    whole = _exact(0)
    whole_geometry = Fraction()
    free = {r: _exact(0) for r in supports}
    geometric = {r: Fraction() for r in supports}
    for i, raw in _clipped_power_cells(atlas, hull):
        cell, value = _integral(raw, atlas.scale, model.atoms[i], model.probe)
        if not cell:
            continue
        whole += value
        whole_geometry += cell
        box = _box(raw)
        for region, (tet_box, planes, _) in supports.items():
            if _can_overlap(box, tet_box):
                part, val = _integral(
                    _clip(raw, planes), atlas.scale, model.atoms[i], model.probe
                )
                geometric[region] += part
                free[region] += val
    if whole_geometry != expected_geometry or any(
        geometric[r] != s[2] for r, s in supports.items()
    ):
        raise ValueError('Power cells must exactly partition each geometric support')
    total = sum(free.values(), _exact(0))
    if max(total.lower, whole.lower) > min(total.upper, whole.upper):
        raise ValueError(
            'Assigned free volumes differ from the independent whole-domain integral'
        )
    if max(total.upper, whole.upper) - min(total.lower, whole.lower) > Fraction(
        1, 10**9
    ):
        raise ArithmeticError('Whole volume reconciliation exceeds 1e-6 angstrom cubed')
    return whole, free
