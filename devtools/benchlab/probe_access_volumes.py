"""Measure static probe-center volumes on strict DFND branches and fixed sections."""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from typing import Any, Literal

from devtools.reference_validator.model import Box, HullDomain, Model, point
from devtools.reference_validator.power_contracts import bounding_box, domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.boundary_volume import coefficient
from devtools.reference_validator.verify.edge_volume import (
    _closest,
    _face_minimum,
    triangle_flux,
)
from devtools.reference_validator.verify.geometry import _squared, contains, volume
from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.core._homogeneous import _cut_faces, homogeneous
from topomt.dfnd.core.probe_regions import ProbeAtlas, _cap, cross, dot, sub
from topomt.dfnd.data import DFNDData


def native_result(
    model: Model, *, backend: Literal['auto', 'python', 'rust'] = 'auto'
) -> tuple[DelaunayFlowNetwork, dict]:
    """Build a strict DFN from the exact received coordinates, radii and source IDs."""
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([[float(x) for x in a.center] for a in model.atoms], 'nm'),
        puw.quantity([float(a.radius) for a in model.atoms], 'nm'),
        atom_indices=[a.source_id for a in model.atoms],
    )
    query = DFNDQuery(
        probe_radius=float(model.probe), connectivity_policy='shared_faces'
    )
    return network, network.get_topography(query=query, backend=backend, min_size=0)


def native_data(
    model: Model, *, backend: Literal['auto', 'python', 'rust'] = 'auto'
) -> DFNDData:
    """Receive a strict result and check its full steric model against the fixture."""
    data = DFNDData(*native_result(model, backend=backend))
    _check_model(data, model)
    return data


def _check_model(data, model):
    graph = data.dfn.region_graph
    if (
        graph is None
        or graph['domain'] != 'closed_atomic_center_hull'
        or graph['contact'] != 'strict_positive_clearance'
    ):
        raise ValueError('Volumes require a strict center-hull DFN')
    atoms = data.mesh.atoms
    received = {
        int(i): (tuple(map(Fraction, p)), Fraction(r))
        for i, p, r in zip(atoms.index_map, atoms.coords, atoms.radii, strict=True)
    }
    if (
        received != {a.source_id: (a.center, a.radius) for a in model.atoms}
        or Fraction(data.dfn.query.probe_radius) != model.probe
    ):
        raise ValueError(
            'The volume model and the DFN use different atoms, radii or probes'
        )
    if not isinstance(model.domain, HullDomain):
        centers = {a.center for a in model.atoms}
        if not set(model.domain.vertices) <= centers or not all(
            contains(model.domain, p) for p in centers
        ):
            raise ValueError('The model domain must equal the atomic-center hull')


def _clip(faces, planes):
    for plane in planes:
        if not faces:
            break
        faces = _cut_faces(faces, plane)
    return faces


def _domain(model, scale, section):
    bounds = bounding_box(model)
    if section is not None:
        low = point(
            [max(a, b) for a, b in zip(bounds.lower, section.lower, strict=True)]
        )
        high = point(
            [min(a, b) for a, b in zip(bounds.upper, section.upper, strict=True)]
        )
        if any(a >= b for a, b in zip(low, high, strict=True)):
            return ()
        bounds = Box(low, high)
    # The box corner order is lexicographic. Each loop runs once around one face.
    corners = [homogeneous(tuple(x * scale for x in p)) for p in bounds.vertices]
    faces = [
        tuple(corners[i] for i in ring)
        for ring in (
            (0, 1, 3, 2),
            (4, 5, 7, 6),
            (0, 1, 5, 4),
            (2, 3, 7, 6),
            (0, 2, 6, 4),
            (1, 3, 7, 5),
        )
    ]
    return _clip(faces, ((p[:3], p[3] * scale) for p in domain_planes(model)))


def _faces_and_volume(raw, scale):
    """Orient each full facet outwards and compute the clipped polyhedron volume."""
    points = {
        p: tuple(Fraction(x, p[3] * scale) for x in p[:3]) for f in raw for p in f
    }
    vertices = tuple(points.values())
    faces = []
    total = Fraction()
    for ring in raw:
        face = [points[p] for p in ring]
        if len(face) < 3:
            continue
        a, b = face[:2]
        for c in face[2:]:
            normal = cross(sub(b, a), sub(c, a))
            if any(normal):
                break
        else:
            continue
        for q in vertices:
            side = dot(normal, sub(q, a))
            if side:
                break
        else:
            # Every vertex lies in this face plane.
            return [], Fraction()
        face = list(_cap(face, normal))
        n = cross(sub(face[1], face[0]), sub(face[2], face[0]))
        if dot(n, normal) * side > 0:
            face.reverse()
        faces.append(face)
        for j in range(1, len(face) - 1):
            total += coefficient(vertices[0], (face[0], face[j], face[j + 1]))
    return faces, total


def _assigned_triangles(face, center, labels):
    """Split a face with different free corner owners at its radial minima."""
    owners = set(labels.values())
    if not owners:
        return
    if len(owners) == 1:
        owner = owners.pop()
        for j in range(1, len(face) - 1):
            yield (face[0], face[j], face[j + 1]), owner
        return
    minimum = _face_minimum(center, face)
    for a, b in zip(face, face[1:] + face[:1], strict=True):
        edge_minimum = _closest(center, a, b)
        # Radial distance grows from the face minimum to the edge and then
        # towards each corner. Free positions in either wedge can reach its corner.
        if a in labels:
            yield (minimum, a, edge_minimum), labels[a]
        if b in labels:
            yield (minimum, edge_minimum, b), labels[b]


def _sum(bounds: Iterable[_Interval]) -> _Interval:
    return sum(bounds, _exact(0))


@dataclass
class VolumeCut:
    """Outward nm³ bounds for finite components on one fixed spatial support."""

    result_key: str
    model: Model
    section: Box | None
    geometric_nm3: Fraction
    by_region: dict[int, _Interval]
    opening_ids: dict[int, tuple[int, ...]]

    @property
    def fit(self) -> _Interval:
        return _sum(self.by_region.values())

    @property
    def ocean(self) -> _Interval:
        return _sum(v for i, v in self.by_region.items() if self.opening_ids[i])

    @property
    def enclosed(self) -> _Interval:
        return _sum(v for i, v in self.by_region.items() if not self.opening_ids[i])


@attributed('dfnd')
def measure_cut(
    data: DFNDData,
    model: Model,
    *,
    section: Box | None = None,
    backend: Literal['auto', 'python', 'rust'] = 'auto',
) -> VolumeCut:
    """Integrate all-atom free volume for each strict component in a fixed section.

    Parameters
    ----------
    data, model
        Strict DFN and matching source-indexed atomic model on its center hull.
    section
        Optional closed box in nm. Paths may leave this box within the hull.
    backend
        Strict point locator used to assign free corners to finite components.

    Returns
    -------
    VolumeCut
        Rational outward volume bounds in nm³. Each finite region is counted once.

    Raises
    ------
    ValueError, ArithmeticError
        Model mismatch, unresolved membership, incomplete coverage or an
        insufficient precision for an analytic edge.
    """
    _check_model(data, model)
    atoms = data.mesh.atoms
    atlas = ProbeAtlas(atoms.coords, atoms.radii, data.dfn.query.probe_radius)
    clipped_hull = _domain(model, atlas.scale, section)
    _, geometric = _faces_and_volume(clipped_hull, atlas.scale)
    if section is None and geometric != volume(model.domain):
        raise ValueError('Clipped domain differs from the specified hull volume')
    graph = data.dfn.region_graph
    assert graph is not None
    openings = {r['id']: tuple(r['opening_ids']) for r in graph['components']}
    totals = {cid: _exact(0) for cid in openings}
    model_atoms = {a.source_id: a for a in model.atoms}

    @cache
    def owner(p):
        if len(openings) == 1:
            # A strictly free corner belongs to the only finite component.
            return next(iter(openings))
        loc = locate_anchor(data, puw.quantity(list(p), 'nm'), backend=backend)
        if loc['component_id'] not in openings:
            raise ValueError(
                f'Free power-cell corner lacks a finite DFND component at {p} nm'
            )
        return loc['component_id']

    partition_volume = Fraction()
    for i in atlas.sites:
        others = sorted(
            (j for j in atlas.sites if j != i),
            key=lambda j: _squared(atlas.xyz[i], atlas.xyz[j]),
        )
        raw = _clip(clipped_hull, (atlas.bisector(i, j) for j in others))
        faces, cell_volume = _faces_and_volume(raw, atlas.scale)
        partition_volume += cell_volume
        atom = model_atoms[int(atoms.index_map[i])]
        radius = atom.radius + model.probe
        for face in faces:
            labels = {p: owner(p) for p in face if _squared(p, atom.center) > radius**2}
            for triangle, cid in _assigned_triangles(face, atom.center, labels):
                totals[cid] += triangle_flux(atom.center, radius, triangle, 128)
    if partition_volume != geometric:
        raise ValueError(
            'Power-cell volumes do not exactly partition the spatial support'
        )
    bounds = {i: v.clip(Fraction(), geometric) for i, v in totals.items()}
    return VolumeCut(
        data.dfn.parameters['result_key'], model, section, geometric, bounds, openings
    )


def _selected(level, anchor, mouth_point):
    if anchor is None and mouth_point is None:
        return {r['id'] for r in level['regions'] if r['opening_ids']}
    if anchor is not None and mouth_point is not None:
        raise ValueError('Choose one target')
    loc = (
        level['anchors'][anchor]
        if anchor is not None
        else level['mouth_points'][mouth_point]
    )
    if loc['access'] == 'excluded':
        return set()
    if loc['access'] not in ('open', 'enclosed') or (
        mouth_point is not None and loc['opening_id'] is None
    ):
        return None
    return {loc['component_id']}


def gain_supports(
    larger: dict,
    smaller: dict,
    interval: dict,
    *,
    anchor: str | None = None,
    mouth_point: str | None = None,
) -> dict[str, Any]:
    """Identify the disjoint spatial gains from the witnessed inclusions on a tree.

    Newly habitable positions are the selected smaller-probe regions minus
    every larger-probe region inside them. The previously habitable gain
    comprises the contained larger regions that could not yet reach the target.
    IDs always refer to the indicated cut.
    """
    if (interval['larger_result_key'], interval['smaller_result_key']) != (
        larger['result_key'],
        smaller['result_key'],
    ):
        raise ValueError('Inclusion witnesses refer to different cuts')
    high = _selected(larger, anchor, mouth_point)
    low = _selected(smaller, anchor, mouth_point)
    if high is None or low is None or not interval['regions']['complete']:
        return dict(
            status='unresolved', reason='Incomplete target or inclusion evidence'
        )
    links = interval['regions']['links']
    if (
        {r['larger_id'] for r in links} != {r['id'] for r in larger['regions']}
        or len(links) != len(larger['regions'])
        or not {r['smaller_id'] for r in links} <= {r['id'] for r in smaller['regions']}
    ):
        raise ValueError('Region inclusions must cover each larger region once')
    children = {r['larger_id'] for r in links if r['smaller_id'] in low}
    if not high <= children:
        raise ValueError('Access to the fixed target decreased at the smaller probe')
    return dict(
        status='resolved',
        larger_result_key=larger['result_key'],
        smaller_result_key=smaller['result_key'],
        anchor=anchor,
        mouth_point=mouth_point,
        smaller_selected_ids=sorted(low),
        larger_contained_ids=sorted(children),
        newly_connected_larger_ids=sorted(children - high),
    )


def access_gain(
    tree: dict[str, Any],
    larger: VolumeCut,
    smaller: VolumeCut,
    *,
    anchor: str | None = None,
    mouth_point: str | None = None,
) -> dict[str, Any]:
    """Partition gained target access between two adjacent cuts on the same support.

    The target defaults to the union of all hull openings. An anchor selects
    its interior branch and a mouth point selects the region meeting that
    physical boundary position. Return both spatial set expressions and their
    outward nm³ bounds. Missing inclusion or target membership is unresolved.
    """
    if (
        larger.section != smaller.section
        or larger.model.atoms != smaller.model.atoms
        or (
            larger.model.domain != smaller.model.domain
            or larger.model.source_sha256 != smaller.model.source_sha256
            or larger.model.frame_index != smaller.model.frame_index
            or larger.model.probe <= smaller.model.probe
        )
    ):
        raise ValueError(
            'Access gain requires the same model and section at decreasing probes'
        )
    interval = next(
        (
            v
            for v in tree['intervals']
            if (v['larger_result_key'], v['smaller_result_key'])
            == (larger.result_key, smaller.result_key)
        ),
        None,
    )
    if interval is None:
        raise ValueError('Volume cuts must match an adjacent interval of the tree')
    levels = {v['result_key']: v for v in tree['levels']}
    parts = gain_supports(
        levels[larger.result_key],
        levels[smaller.result_key],
        interval,
        anchor=anchor,
        mouth_point=mouth_point,
    )
    if parts['status'] == 'resolved':
        new = _sum(smaller.by_region[i] for i in parts['smaller_selected_ids']) - _sum(
            larger.by_region[i] for i in parts['larger_contained_ids']
        )
        parts['newly_habitable'] = new.clip(Fraction(), smaller.geometric_nm3)
        parts['newly_connected'] = _sum(
            larger.by_region[i] for i in parts['newly_connected_larger_ids']
        )
    return parts
