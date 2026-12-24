"""Qualify an exact projected patch for two captured planar participants."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path

import molsysmt as msm

import topomt as tpm
from devtools.benchlab.catalog_topology import STUDIES, _received_model
from devtools.benchlab.contact_only_interface import CUTOFF, _measure_pairs, _scope
from devtools.benchlab.fused_bank_participants import SELECTIONS, _resolve_groups
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_atom_roles import _atlas
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.probe_regions import _cap, _clip, cross, dot, sub
from topomt.dfnd.core.section_partition import face_polygon, integer_plane, solid_clip

INPUT = STUDIES / 'planar_interface_patch' / 'input.pdb'
INPUT_SHA256 = '845853152895006f3f968ae7d69c3fc2742ca3485ac9b30d59d0484250b816e2'
_NORMAL = (1, 0, 0)
_OCCURRENCE_ERROR = (
    'Projected support requires its original source occurrence and frame'
)
_ENDPOINT_ERROR = 'The declaration has different captured participant endpoints'


def _capture(source, frame):
    return tpm.get_topography(
        source,
        method='dfnd',
        selection='chain_id != "X"',
        structure_indices=frame,
        probe_radius=puw.quantity(F(3, 2), 'nm'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        workers=1,
        backend='python',
        min_size=0,
    )


def _clip_polygon(subject, boundary, plane_normal=_NORMAL):
    """Exact closed intersection of two polygons in the same plane."""
    if not subject or not boundary:
        return ()
    for a, b in pairwise((*boundary, boundary[0])):
        normal = cross(sub(b, a), plane_normal)
        retained = _clip([subject], (normal, dot(normal, a)), False)
        if not retained:
            return ()
        (subject,) = retained
    return _cap(set(subject), plane_normal)


def _area(polygon):
    if len(polygon) < 3:
        return F(0)
    return abs(sum(cross(a, b)[0] for a, b in pairwise((*polygon, polygon[0])))) / 2


def _project(groups, by_id):
    endpoints = [[by_id[i].center for i in ids] for ids in groups.values()]
    (left,), (right,) = [set(p[0] for p in points) for points in endpoints]
    if left >= right:
        raise ValueError('The facing-plane control requires ordered, distinct planes')
    middle = (left + right) / 2
    faces = [
        _cap({(middle, y, z) for _, y, z in points}, _NORMAL) for points in endpoints
    ]
    # Independently reconstruct the overlap of the expected two rectangles.
    bounds = []
    for face in faces:
        axes = [sorted({p[i] for p in face}) for i in (1, 2)]
        if any(len(axis) != 2 for axis in axes) or len(face) != 4:
            raise ValueError('The planar area control requires full rectangular faces')
        bounds.append(axes)
    widths = [min(a[1], b[1]) - max(a[0], b[0]) for a, b in zip(*bounds, strict=True)]
    reference_dim = None if min(widths) < 0 else sum(w > 0 for w in widths)
    reference_area = max(F(0), widths[0]) * max(F(0), widths[1])
    patch = _clip_polygon(*faces)
    dimension = None if not patch else min(len(patch) - 1, 2)
    if _area(patch) != reference_area or dimension != reference_dim:
        raise ArithmeticError(
            'Polygon clipping differs from the exact rectangle overlap'
        )
    return middle, right - left, patch, dimension, reference_area


def _section_cover(data, atlas, inventory, middle, patch):
    section = integer_plane(_NORMAL, middle * atlas.scale)
    pieces = []
    for tid, row in inventory['cells'].items():
        corners = [homogeneous(atlas.xyz[i]) for i in data.network.tetra_atoms[tid]]
        shell = tuple(combinations(corners, 3))
        left = solid_clip(shell, section)
        polygon = _cap(
            {tuple(F(x, atlas.scale) for x in p) for p in face_polygon(left, section)},
            _NORMAL,
        )
        if not _area(polygon):
            continue
        inside = _clip_polygon(polygon, patch)
        area = _area(inside)
        if area:
            pieces.append((tid, row['atom_indices'], inside, area))
    if sum(row[3] for row in pieces) != _area(patch) or any(
        _area(_clip_polygon(a[2], b[2])) for a, b in combinations(pieces, 2)
    ):
        raise ArithmeticError('The native dry slice does not cover the patch once')
    return [
        dict(
            tetrahedron_id=tid,
            atom_indices=ids,
            polygon_nm=[list(map(str, p)) for p in polygon],
            area_nm2=str(area),
        )
        for tid, ids, polygon, area in pieces
    ]


def _assess(topo, occurrence, digest):
    if _scope(topo.input_context) != occurrence:
        raise ValueError(_OCCURRENCE_ERROR)
    data = topo.dfnd
    model = _received_model(data, digest)
    by_id = {a.source_id: a for a in model.atoms}
    # An independently chosen corner sphere covers all source centers.
    # The complete center hull is therefore dry at this probe.
    corner = model.atoms[0]
    if (
        max(_squared(a.center, corner.center) for a in model.atoms)
        >= (corner.radius + model.probe) ** 2
    ):
        raise ArithmeticError('The analytical exclusion bound fails')
    inventory = data.get_face_contacts()
    graph = data.dfn.region_graph
    if (
        len(topo)
        or graph['components']
        or graph['openings']
        or len(data.dfn.components.dry) != 1
        or any(row['state'] != 'dry' for row in inventory['cells'].values())
    ):
        raise ArithmeticError('Native DFND does not reproduce the fully dry control')
    pairs = _measure_pairs(topo, occurrence, SELECTIONS)
    groups = pairs['participant_source_indices']
    middle, gap, patch, dimension, area = _project(groups, by_id)
    if gap > CUTOFF:
        status = 'gap_excluded'
    elif dimension is None:
        status = 'empty'
    elif dimension < 2:
        status = 'zero_area'
    else:
        status = 'measured'
    pieces = (
        _section_cover(data, _atlas(model), inventory, middle, patch)
        if status == 'measured'
        else []
    )
    return dict(
        frame_index=pairs['frame_index'],
        participant_source_indices=groups,
        plane_x_nm=str(middle),
        gap_nm=str(gap),
        projection_dimension=dimension,
        projected_area_nm2=str(area),
        projected_polygon_nm=[list(map(str, p)) for p in patch],
        patch_status=status,
        patch_area_nm2=str(area)
        if status == 'measured'
        else ('0' if status == 'zero_area' else None),
        dry_section_pieces=pieces,
        qualifying_atom_pairs=len(pairs['pairs']),
        atom_pair_witnesses=pairs['pairs'],
        mesh_key=inventory['mesh_key'],
        result_key=inventory['result_key'],
    )


def _read_declaration(topo, declared):
    if _scope(topo.input_context) != declared['scope']:
        raise ValueError(_OCCURRENCE_ERROR)
    participants = _resolve_groups(topo.input_context, SELECTIONS)
    if participants != declared['participant_source_indices']:
        raise ValueError(_ENDPOINT_ERROR)
    return dict(
        origin='declared',
        frame_index=topo.input_context.structure_index,
        participant_source_indices=participants,
    )


def _reject_read(reader, *args, reason=_OCCURRENCE_ERROR):
    try:
        reader(*args)
    except ValueError as exc:
        if str(exc) == reason:
            return True
        raise
    raise ArithmeticError('The trial accepted foreign geometry for the declared source')


def study_patches() -> dict:
    """Measure planar patches and replay a declared association independently."""
    digest = sha256(INPUT.read_bytes()).hexdigest()
    if digest != INPUT_SHA256:
        raise ValueError('The captured planar fixture differs from the checked PDB')
    source = msm.convert(str(INPUT), to_form='molsysmt.MolSys')
    captures = [_capture(source, frame) for frame in range(6)]
    scopes = [_scope(topo.input_context) for topo in captures]
    rows = [
        _assess(topo, scope, digest)
        for topo, scope in zip(captures, scopes, strict=True)
    ]
    negative = captures[4]
    declaration = dict(
        scope=scopes[4],
        participant_source_indices=rows[4]['participant_source_indices'],
    )
    association = _read_declaration(negative, declaration)
    clone, declared, measured, measured_scope = _restore(
        (negative, declaration, captures[1], scopes[1])
    )
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if (
            _read_declaration(clone, declared) != association
            or _assess(measured, measured_scope, digest) != rows[1]
        ):
            raise ArithmeticError(
                'Saved readback changed the patch or declared endpoints'
            )
    independent = _capture(source, 4)
    if independent.dfnd.dfn.parameters['result_key'] != rows[4]['result_key']:
        raise ArithmeticError(
            'The independent occurrence must match the numerical result key'
        )
    endpoints = declaration['participant_source_indices']
    changed = {
        **declaration,
        'participant_source_indices': {**endpoints, 'B': endpoints['B'][:-1]},
    }
    return dict(
        schema='topomt.benchlab.planar-interface-patch/1',
        input_sha256=digest,
        maximum_orthogonal_gap_nm=str(CUTOFF),
        frames=rows,
        declared_negative=dict(association=association, assessment=rows[4]),
        capture_checks=dict(
            saved_and_units_preserved=True,
            wrong_frame_patch_rejected=_reject_read(
                _assess, captures[0], scopes[1], digest
            ),
            independent_declaration_rejected=_reject_read(
                _read_declaration, independent, declaration
            ),
            changed_participants_rejected=_reject_read(
                _read_declaration, negative, changed, reason=_ENDPOINT_ERROR
            ),
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_patches())
