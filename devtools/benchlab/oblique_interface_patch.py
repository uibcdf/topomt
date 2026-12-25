"""Qualify one supplied oblique patch on the native dry mesh."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path

import molsysmt as msm
import numpy as np

from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.contact_only_interface import _scope
from devtools.benchlab.fused_bank_participants import SELECTIONS, _resolve_groups
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_atom_roles import _atlas
from devtools.benchlab.planar_interface_patch import (
    INPUT,
    INPUT_SHA256,
    _capture,
    _clip_polygon,
    _reject_read,
)
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.probe_regions import _cap, cross, dot
from topomt.dfnd.core.section_partition import face_polygon, integer_plane, solid_clip

_NORMAL = (1, 1, 0)
_NORM_SQUARED = dot(_NORMAL, _NORMAL)
_FRAME_ERROR = 'The oblique patch requires its original source occurrence and frame'


def _area_x(polygon):
    """Return the unsigned x component of the polygon area vector, in nm²."""
    if len(polygon) < 3:
        return F(0)
    return abs(sum(cross(a, b)[0] for a, b in pairwise((*polygon, polygon[0])))) / 2


def _area_squared(polygon):
    return _area_x(polygon) ** 2 * _NORM_SQUARED


def _projection(groups, positions):
    endpoints = [[positions[i] for i in indices] for indices in groups.values()]
    (left,), (right,) = [set(dot(_NORMAL, p) for p in group) for group in endpoints]
    if left >= right:
        raise ArithmeticError('The participant planes must be distinct and ordered')
    middle = (left + right) / 2
    footprints = []
    for group in endpoints:
        projected = set()
        for p in group:
            step = (middle - dot(_NORMAL, p)) / _NORM_SQUARED
            projected.add(tuple(x + step * n for x, n in zip(p, _NORMAL, strict=True)))
        footprints.append(_cap(projected, _NORMAL))
    return middle, _clip_polygon(*footprints, _NORMAL)


def _sections(data, atlas, inventory, middle, patch):
    plane = integer_plane(_NORMAL, middle * atlas.scale)
    sections = []
    for tid, row in inventory['cells'].items():
        corners = [homogeneous(atlas.xyz[i]) for i in data.network.tetra_atoms[tid]]
        section = face_polygon(
            solid_clip(tuple(combinations(corners, 3)), plane), plane
        )
        polygon = _cap({tuple(F(x, atlas.scale) for x in p) for p in section}, _NORMAL)
        clipped = _clip_polygon(polygon, patch, _NORMAL)
        if _area_x(clipped):
            sections.append((tid, row['atom_indices'], clipped))
    if sum(_area_x(polygon) for _, _, polygon in sections) != _area_x(patch) or any(
        _area_x(_clip_polygon(a[2], b[2], _NORMAL))
        for a, b in combinations(sections, 2)
    ):
        raise ArithmeticError('The original dry sections do not cover the patch once')
    return sections


def _assess(topo, occurrence):
    if _scope(topo.input_context) != occurrence:
        raise ValueError(_FRAME_ERROR)
    data = topo.dfnd
    model = _received_model(data, INPUT_SHA256)
    atom = model.atoms[0]
    if (
        max(_squared(a.center, atom.center) for a in model.atoms)
        >= (atom.radius + model.probe) ** 2
    ):
        raise ArithmeticError('One expanded atom must exclude the whole center hull')
    inventory = data.get_face_contacts()
    graph = data.dfn.region_graph
    if (
        len(topo)
        or graph['components']
        or graph['openings']
        or len(data.dfn.components.dry) != 1
        or any(cell['state'] != 'dry' for cell in inventory['cells'].values())
    ):
        raise ArithmeticError('The oblique control requires one fully dry bank')
    groups = _resolve_groups(topo.input_context, SELECTIONS)
    middle, patch = _projection(groups, {a.source_id: a.center for a in model.atoms})
    # The original 1/8 nm² rectangle stretches by sqrt(2) along its y side.
    reference = F(1, 8) ** 2 * 2
    if _area_squared(patch) != reference:
        raise ArithmeticError(
            'The clipped overlap differs from the transformed rectangle'
        )
    sections = _sections(data, _atlas(model), inventory, middle, patch)
    return dict(
        schema='topomt.benchlab.oblique-interface-patch/1',
        original_input_sha256=INPUT_SHA256,
        frame_index=topo.input_context.structure_index,
        transform=['x-y', 'x+y', 'z'],
        probe_radius_nm=str(model.probe),
        participant_source_indices=groups,
        normal=list(_NORMAL),
        plane_offset_nm=str(middle),
        area_squared_nm4=str(reference),
        polygon_nm=[list(map(str, p)) for p in patch],
        carrier_count=len(sections),
        dry_sections=[
            dict(
                tetrahedron_id=tid,
                atom_indices=indices,
                polygon_nm=[list(map(str, p)) for p in polygon],
                area_squared_nm4=str(_area_squared(polygon)),
            )
            for tid, indices, polygon in sections
        ],
        mesh_key=inventory['mesh_key'],
        result_key=inventory['result_key'],
    )


def oblique_source():
    """Load and transform the frozen planar control in fixed nm coordinates."""
    if sha256(INPUT.read_bytes()).hexdigest() != INPUT_SHA256:
        raise ValueError('The original planar fixture has changed')
    source = msm.convert(str(INPUT), to_form='molsysmt.MolSys')
    coords = puw.get_value(source.structures.coordinates, to_unit='nm')
    x, y, z = np.moveaxis(coords, -1, 0)
    source.structures.coordinates = puw.quantity(
        np.stack((x - y, x + y, z), axis=-1), 'nm'
    )
    return source


def study_oblique() -> dict:
    """Replay exact oblique coverage and source identity across saved readback."""
    source = oblique_source()
    topo = _capture(source, 1)
    scope = _scope(topo.input_context)
    result = _assess(topo, scope)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if _assess(_restore(topo), scope) != result:
            raise ArithmeticError('Saved readback changed the patch')
    return dict(
        result,
        saved_readback=True,
        foreign_frame_rejected=_reject_read(
            _assess, _capture(source, 0), scope, reason=_FRAME_ERROR
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_oblique())
