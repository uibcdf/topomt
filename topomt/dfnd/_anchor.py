"""Internal point queries on the finite strict DFN of a single frame and probe."""

from fractions import Fraction
from functools import cached_property
from numbers import Real
from typing import Any, Literal

import numpy as np

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from .core._homogeneous import homogeneous, power_numerator
from .core.probe_regions import height
from .data import DFNDData
from .region_graph import _probe_atlas

_MIN_BOX_CELLS = 128
_MIN_BIN_SITES = 96


class _TetrahedronBoxes:
    """Filter candidates against the immutable binary64 site coordinates."""

    def __init__(self, coordinates, tetrahedra):
        corners = coordinates[tetrahedra]
        self.lower = corners.min(axis=1)
        self.upper = corners.max(axis=1)

    def candidates(self, point):
        try:
            rounded = np.asarray(point, dtype=np.float64)
        except OverflowError:
            return None
        # Rounding is monotone and the box endpoints are already binary64.
        # An exact point in a closed box stays inside when rounded. Only the
        # exact plane tests may accept a cell or identify an incident face.
        return np.flatnonzero(
            ((self.lower <= rounded) & (rounded <= self.upper)).all(axis=1)
        )


class _AnchorLookup:
    """Reuse candidate filters for one strict result and its prepared atlas."""

    def __init__(self, data, graph, atlas):
        self.data = data
        self.graph = graph
        self.atlas = atlas

    @cached_property
    def boxes(self):
        mesh = self.data.network
        if len(mesh.tetra_atoms) >= _MIN_BOX_CELLS:
            return _TetrahedronBoxes(mesh.atom_coords, mesh.tetra_atoms)
        return None

    def locate(self, position):
        return _locate_anchor(
            self.data,
            self.graph,
            position,
            self.atlas,
            boxes=self.boxes,
            binned_fit=len(self.atlas.sites) >= _MIN_BIN_SITES,
        )


def _coordinates_nm(coordinates):
    if not puw.is_quantity(coordinates) or not puw.check(
        coordinates, dimensionality={'[L]': 1}
    ):
        raise ValueError('Anchor coordinates require explicit length units')
    values = np.asarray(puw.get_value(coordinates))
    if values.shape != (3,):
        raise ValueError('An anchor must have three coordinates')
    if any(isinstance(x, bool) or not isinstance(x, Real) for x in values.tolist()):
        raise ValueError('Anchor coordinates must be finite real numbers')
    try:
        nm = np.asarray(puw.get_value(coordinates, to_unit='nm'))
        return tuple(Fraction(x) for x in nm.tolist())
    except (ValueError, TypeError, OverflowError) as exc:
        raise ValueError('Anchor coordinates must be finite real numbers') from exc


def _containing_cells(atlas, tetrahedra, point, candidates=None):
    """Retain every full-dimensional closed carrier and its incident faces."""
    for tid in range(len(tetrahedra)) if candidates is None else map(int, candidates):
        row = tetrahedra[tid]
        atoms = tuple(sorted(map(int, row)))
        corners = [atlas.xyz[i] for i in atoms]
        if any(
            x < min(axis) or x > max(axis)
            for x, axis in zip(point, zip(*corners), strict=True)
        ):
            continue
        planes = atlas.planes(atoms)
        if not planes:
            continue
        sides = {face: height(plane, point) for face, plane in planes.items()}
        if max(sides.values()) <= 0:
            yield tid, atoms, {f: planes[f] for f, side in sides.items() if side == 0}


def _local_region(atlas, atoms, point, nodes, ids):
    if len(ids) < 2:
        return ids[0] if ids else None
    # The projection rule can pick a different witness from a full power
    # partition. Locate both the anchor and the recorded witnesses on that
    # same partition before comparing their labels.
    support = atlas.support(atoms)
    if not support.pieces:
        return None
    piece = support.locate_free(point)
    matches = []
    for rid in ids:
        witness = tuple(Fraction(x) * atlas.scale for x in nodes[rid]['witness_nm'])
        if support.locate_free(witness) == piece:
            matches.append(rid)
    return matches[0] if len(matches) == 1 else None


def _incident_patch(atlas, point, face, atom_map, graph, region_id):
    source = sorted(int(atom_map[i]) for i in face)
    patches = [
        graph['patches'][pid]
        for pid in graph['nodes'][region_id]['patch_ids']
        if graph['patches'][pid]['atom_indices'] == source
    ]
    if len(patches) == 1:
        return patches[0]['id']
    if patches:
        piece = atlas.support(face).locate_free(point)
        witness = atlas.witnesses_nm(piece)
        for patch in patches:
            if patch['witness_nm'] == witness:
                return patch['id']
    return None


@attributed('dfnd')
def locate_anchor(
    data: DFNDData,
    coordinates: Any,
    *,
    backend: Literal['auto', 'python', 'rust'] = 'auto',
) -> dict[str, Any]:
    """Locate one probe center and its reachable hull openings in a strict result.

    Parameters
    ----------
    data : DFNDData
        Captured shared-face query at the required probe and frame.
    coordinates : length quantity
        One Cartesian position of the probe center, in the captured frame.
    backend : {'auto', 'python', 'rust'}
        Exact support locator used where multiple local pieces require it.

    Returns
    -------
    dict
        Exact received position in rational nm, fit, hull location, incident
        region and patch IDs, finite component and its reachable openings.
        An empty openings list certifies enclosure. A null value means the
        question is inapplicable or membership could not be established.
        All IDs refer to this result and its source atom map.

    Raises
    ------
    ValueError
        The result lacks strict geometry or the anchor is invalid.
    """
    graph = data.dfn.region_graph
    if graph is None:
        raise ValueError(
            'Anchor location requires the shared_faces connectivity policy'
        )
    position = _coordinates_nm(coordinates)
    atlas = _probe_atlas(data.network, data.dfn.query.probe_radius, backend)
    return _locate_anchor(data, graph, position, atlas)


def _locate_anchor(data, graph, position, atlas, *, boxes=None, binned_fit=False):
    """Locate a received Cartesian point using an already prepared atlas."""
    network = data.network
    point = tuple(x * atlas.scale for x in position)
    h = homogeneous(point)
    power = (
        atlas._fit_power_sign(h)
        if binned_fit
        else min(
            power_numerator(h, atlas.xyz[i], atlas.weights[i]) for i in atlas.sites
        )
    )
    fit = 'free'
    if power <= 0:
        fit = 'overlap' if power < 0 else 'contact'
    candidates = boxes.candidates(position) if boxes is not None else None
    cells = list(_containing_cells(atlas, network.tetra_atoms, point, candidates))
    hull = 'outside'
    if cells:
        on_hull = any(
            all(height(plane, center) <= 0 for center in atlas.xyz)
            for _, _, faces in cells
            for plane in faces.values()
        )
        hull = 'boundary' if on_hull else 'interior'
    context = data.input_context
    result: dict[str, Any] = dict(
        anchor_nm=[str(x) for x in position],
        probe_radius_nm=data.dfn.query.probe_radius,
        structure_index=context.structure_index if context is not None else None,
        result_key=data.dfn.parameters['result_key'],
        hull=hull,
        fit=fit,
        tetrahedron_ids=[tid for tid, _, _ in cells],
        region_ids=[],
        patch_ids=[],
        component_id=None,
        openings=None,
        access='unresolved',
    )
    if not cells and not any(cell['rule'] != 'flat' for cell in graph['cells']):
        result.update(
            hull='unresolved', reason='The mesh has no full-dimensional carrier'
        )
        return result
    if not cells or fit != 'free':
        result['access'] = 'outside' if not cells else 'excluded'
        return result

    by_id = {cell['tetrahedron_id']: cell for cell in graph['cells']}
    regions, patches = [], set()
    for tid, atoms, faces in cells:
        cell = by_id.get(tid)
        rid = (
            _local_region(atlas, atoms, point, graph['nodes'], cell['region_ids'])
            if cell
            else None
        )
        if rid is None:
            result['reason'] = (
                'A containing tetrahedron has no unique matching free region'
            )
            return result
        regions.append(rid)
        for face in faces:
            pid = _incident_patch(
                atlas, point, face, network.atom_indices_map, graph, rid
            )
            if pid is None:
                result['reason'] = 'An incident face has no matching free patch'
                return result
            patches.add(pid)

    owners = {graph['nodes'][rid]['component_id'] for rid in regions}
    if len(owners) != 1:
        result['reason'] = (
            'Incident free regions disagree on finite component ownership'
        )
        return result
    owner = owners.pop()
    component = graph['components'][owner - 1]
    openings = [
        dict(id=oid, patch_ids=list(graph['openings'][oid - 1]['patch_ids']))
        for oid in component['opening_ids']
    ]
    result.update(
        component_id=owner,
        region_ids=sorted(regions),
        patch_ids=sorted(patches),
        openings=openings,
        access='open' if openings else 'enclosed',
    )
    return result
