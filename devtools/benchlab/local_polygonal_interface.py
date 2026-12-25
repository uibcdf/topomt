"""Qualify the exact dry support of two triangular participant footprints."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import topomt as tpm
from devtools.benchlab.catalog_topology import STUDIES, _received_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw

INPUT = STUDIES / 'local_polygonal_interface' / 'input.pdb'
SEAM = INPUT.with_name('seam.pdb')
FOOTPRINT_GAP = INPUT.with_name('footprint_gap.pdb')
FOOTPRINT_OVERLAP = INPUT.with_name('footprint_overlap.pdb')
FOOTPRINT_RING = INPUT.with_name('footprint_ring.pdb')
FOOTPRINT_POINT_CONTACT = INPUT.with_name('footprint_point_contact.pdb')
FOOTPRINT_TWO_HOLES = INPUT.with_name('footprint_two_holes.pdb')
_GAP_SHA256 = 'fa1151ae937172809a1ebd1153e7d3931eec0ee1bc36e0e78bd45d70bf76cb43'
_OVERLAP_SHA256 = '22a8bc9ff29ac69b49b12f5ab5189be6d28105f2596d5201f505d223b6c767cd'
_RING_SHA256 = 'b3978bf2f0e7283df3be8b59c79995509591391465aa23042a9e903c55304863'
_POINT_SHA256 = '34516488342c9a06e508dae05f2c046d63cca742274a4c36a57378dbd69de6ea'
_TWO_HOLES_SHA256 = 'a4d68898e3aa10b83b96a47a0e545a92445baa1fec692cdb105ce1fbf3b8e3bf'
A = 'chain_id == "A"'
B = 'chain_id == "B"'
_INPUTS = {
    INPUT: '8b5757510786bc6f799f5a845a66e1006af52dacc829b9d9b8240a468b3a64c5',
    SEAM: '18f301b38098cc28c3e737c8a25bf0ccda56f1628b33ed529bcdaba516bc951f',
}
_GAP = puw.quantity(0.25, 'nm')
_PATCH = {(F(0), F(1, 8), F(0)), (F(0), F(1, 2), F(0)), (F(0), F(1, 8), F(3, 8))}
_AREA = F(9, 128)
_INTERIOR = {
    INPUT: (F(0), F(5, 32), F(1, 4)),
    SEAM: (F(0), F(19, 64), F(11, 64)),
}


def capture(path=INPUT, probe=0.5):
    """Run the strict public query on one frozen BenchLab input."""
    return tpm.get_topography(
        str(path),
        method='dfnd',
        probe_radius=puw.quantity(probe, 'nm'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        backend='python',
        workers=1,
    )


def _clear(model, point):
    return all(
        _squared(point, atom.center) > (atom.radius + model.probe) ** 2
        for atom in model.atoms
    )


def _piece_row(model, piece):
    atoms = {a.source_id: a for a in model.atoms}
    witnesses = [
        candidate.source_id
        for candidate in model.atoms
        if all(
            _squared(atoms[i].center, candidate.center)
            < (candidate.radius + model.probe) ** 2
            for i in piece.atom_indices
        )
    ]
    if not witnesses:
        raise ArithmeticError(
            'The trial needs an independent whole-carrier exclusion witness'
        )
    return dict(
        tetrahedron_id=piece.tetrahedron_id,
        atom_indices=list(piece.atom_indices),
        polygon_nm=[list(map(str, p)) for p in piece.polygon_nm],
        area_nm2=str(piece.area_nm2),
        covering_atom_indices=witnesses,
    )


def _measure(path):
    topo = capture(path)
    model = _received_model(topo.dfnd, _INPUTS[path])
    # The midpoint between spectator 6 and the centroid of triangle B
    # lies inside their tetrahedron and gives an independent wet point.
    b = [model.atoms[i].center for i in (3, 4, 5)]
    far = tuple(
        (v + sum(row) / 3) / 2
        for v, row in zip(model.atoms[6].center, zip(*b, strict=True), strict=True)
    )
    if not _clear(model, far) or not topo.dfnd.dfn.region_graph['components']:
        raise ArithmeticError(
            'The patch control needs an independently wet region elsewhere'
        )
    aid = topo.declare_interface(A, B)
    fid = topo.register_projected_interface(aid, axis='x', maximum_gap=_GAP)
    rel = topo.get_interface_realization(fid)
    patch = rel.patch
    if patch.area_nm2 != _AREA or set(patch.polygon_nm) != _PATCH:
        raise ArithmeticError(
            'The projected area differs from the exact triangle overlap'
        )
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if _restore(topo).get_interface_realization(fid) != rel:
            raise ArithmeticError('Readback changed the realization')
    return dict(
        input_sha256=_INPUTS[path],
        template='shifted_right_triangles',
        probe_radius_nm=str(model.probe),
        mesh_key=patch.context.geometry_key,
        result_key=patch.context.result_key,
        participant_source_indices=[
            list(p.atom_indices) for p in rel.association.participants
        ],
        relation_kind=rel.kind,
        area_nm2=str(_AREA),
        wet_witness_nm=list(map(str, far)),
        carriers=[_piece_row(model, p) for p in patch.carriers],
        opposite_face_contacts=[
            _piece_row(model, p) for p in patch.opposite_face_contacts
        ],
    )


def _reject(path):
    topo = capture(path, probe=0.0625)
    model = _received_model(topo.dfnd, _INPUTS[path])
    witness = _INTERIOR[path]
    _, y, z = witness
    if not (y > F(1, 8) and z > 0 and y + z < F(1, 2)) or not _clear(model, witness):
        raise ArithmeticError(
            'The negative control needs an exactly free point inside the patch'
        )
    aid = topo.declare_interface(A, B)
    result = topo.evaluate_projected_interface(aid, axis='x', maximum_gap=_GAP)
    if result.status != 'wet_carrier' or result.projected_area_nm2 != _AREA:
        raise ArithmeticError('The wet projected patch was not distinguished')
    return dict(
        probe_radius_nm=str(model.probe),
        result_key=result.context.result_key,
        projected_area_nm2=str(result.projected_area_nm2),
        wet_carrier_ids=list(result.wet_carrier_ids),
        wet_witness_nm=list(map(str, witness)),
    )


def study_local_interface() -> dict:
    """Compare the local, shared-face and negative controls."""
    if any(
        sha256(path.read_bytes()).hexdigest() != digest
        for path, digest in _INPUTS.items()
    ):
        raise ValueError('A frozen polygonal fixture has changed')
    local, seam = _measure(INPUT), _measure(SEAM)
    wet, wet_seam = _reject(INPUT), _reject(SEAM)
    if (
        len(local['carriers']) != 5
        or local['opposite_face_contacts']
        or len(seam['carriers']) != 1
        or len(seam['opposite_face_contacts']) != 1
        or {
            p['tetrahedron_id']
            for p in seam['carriers'] + seam['opposite_face_contacts']
        }
        != set(wet_seam['wet_carrier_ids'])
    ):
        raise ArithmeticError(
            'The trial did not preserve the expected signed face incidence'
        )
    return dict(
        schema='topomt.benchlab.local-polygonal-interface/1',
        local=local,
        seam=seam,
        wet=wet,
        wet_seam=wet_seam,
    )


def study_footprint_gap() -> dict:
    """Compare one convex envelope with two supplied disjoint footprints."""
    if sha256(FOOTPRINT_GAP.read_bytes()).hexdigest() != _GAP_SHA256:
        raise ValueError('The frozen footprint gap fixture has changed')
    topo = capture(FOOTPRINT_GAP, probe=1.5)
    model = _received_model(topo.dfnd, _GAP_SHA256)
    witness = model.atoms[0]
    if (
        any(
            _squared(witness.center, a.center) >= (witness.radius + model.probe) ** 2
            for a in model.atoms
        )
        or topo.dfnd.dfn.region_graph['components']
    ):
        raise ArithmeticError('The footprint gap control needs a fully dry envelope')

    def area(selection):
        aid = topo.declare_interface(selection, B)
        patch = topo.evaluate_projected_interface(aid, axis='x', maximum_gap=_GAP)
        if patch.status != 'measured':
            raise ArithmeticError('Expected a measured projected envelope')
        return patch

    whole = area('chain_id != "B"')
    separated = [area(s).area_nm2 for s in (A, 'chain_id == "C"')]
    if whole.area_nm2 != F(1, 2) or separated != [F(1, 8), F(1, 8)]:
        raise ArithmeticError(
            'The projected areas differ from the three exact rectangle controls'
        )
    return dict(
        schema='topomt.benchlab.footprint-gap/1',
        input_sha256=_GAP_SHA256,
        mesh_key=whole.context.geometry_key,
        result_key=whole.context.result_key,
        convex_area_nm2=str(whole.area_nm2),
        supplied_disjoint_areas_nm2=list(map(str, separated)),
        gap_filled_by_convex_envelope_nm2=str(whole.area_nm2 - sum(separated)),
    )


def study_footprint_union() -> dict:
    """Check exact union coverage for disjoint and overlapping subfootprints."""
    rows = {}
    c = 'chain_id == "C"'
    for name, path, digest, part_area, union_area in (
        ('gap', FOOTPRINT_GAP, _GAP_SHA256, F(1, 8), F(1, 4)),
        ('overlap', FOOTPRINT_OVERLAP, _OVERLAP_SHA256, F(5, 16), F(1, 2)),
    ):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('A frozen footprint union fixture has changed')
        topo = capture(path, probe=1.5)
        model = _received_model(topo.dfnd, digest)
        blocker = model.atoms[0]
        if any(
            _squared(blocker.center, a.center) >= (blocker.radius + model.probe) ** 2
            for a in model.atoms
        ):
            raise ArithmeticError('The union control needs an independently dry hull')
        aid = topo.declare_interface('chain_id != "B"', B)
        fid = topo.register_projected_interface(
            aid, axis='x', maximum_gap=_GAP, subfootprints=(A, B, c)
        )
        patch = topo.get_feature_interface_patch(fid)
        separate = [
            topo.evaluate_projected_interface(
                topo.declare_interface(s, B), axis='x', maximum_gap=_GAP
            )
            for s in (A, c)
        ]
        if (
            patch.area_nm2 != union_area
            or any(p.area_nm2 != part_area for p in separate)
            or sum(p.area_nm2 for p in patch.carriers) != union_area
        ):
            raise ArithmeticError(
                'Projected union coverage differs from the independent rectangle areas'
            )
        rows[name] = dict(
            input_sha256=digest,
            mesh_key=patch.context.geometry_key,
            result_key=patch.context.result_key,
            supplied_areas_nm2=[str(part_area)] * 2,
            admitted_area_nm2=str(patch.area_nm2),
            admitted_area_squared_nm4=str(patch.area_squared_nm4),
            shared_area_nm2=str(2 * part_area - union_area),
            polygon_parts_nm=[
                [list(map(str, p)) for p in polygon] for polygon in patch.polygons_nm
            ],
            carrier_areas_nm2=[
                [piece.tetrahedron_id, str(piece.area_nm2)] for piece in patch.carriers
            ],
            subfootprint_atom_indices=patch.subfootprint_atom_indices,
        )
    return dict(schema='topomt.benchlab.footprint-union/1', **rows)


def study_footprint_topology() -> dict:
    """Check open gaps, edge contacts, point contacts and a bounded hole."""
    rows = {}
    for name, path, digest, chains, area, expected in (
        ('gap', FOOTPRINT_GAP, _GAP_SHA256, 'AC', F(1, 4), (2, 2, 0)),
        ('edge_contact', FOOTPRINT_OVERLAP, _OVERLAP_SHA256, 'AC', F(1, 2), (1, 1, 0)),
        (
            'point_contact',
            FOOTPRINT_POINT_CONTACT,
            _POINT_SHA256,
            'AC',
            F(5, 8),
            (1, 2, 0),
        ),
        ('ring', FOOTPRINT_RING, _RING_SHA256, 'ACDE', F(3, 4), (1, 1, 1)),
    ):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('A frozen footprint topology fixture has changed')
        topo = capture(path, probe=1.5)
        model = _received_model(topo.dfnd, digest)
        owner = model.atoms[0]
        if any(
            _squared(a.center, owner.center) >= (owner.radius + model.probe) ** 2
            for a in model.atoms
        ):
            raise ArithmeticError(
                'The footprint control needs an independently dry hull'
            )
        aid = topo.declare_interface('chain_id != "B"', B)
        fid = topo.register_projected_interface(
            aid,
            axis='x',
            maximum_gap=_GAP,
            subfootprints=tuple(f'chain_id == "{c}"' for c in (*chains, 'B')),
        )
        patch = topo.get_feature_interface_patch(fid)
        shape = patch.get_footprint_topology()
        if (
            patch.area_nm2 != area
            or shape is None
            or (
                len(shape.closed_components),
                len(shape.area_components),
                shape.hole_count,
            )
            != expected
        ):
            raise ArithmeticError(
                'The projected topology differs from the independent control'
            )
        rows[name] = dict(
            input_sha256=digest,
            mesh_key=patch.context.geometry_key,
            result_key=patch.context.result_key,
            area_nm2=str(patch.area_nm2),
            covering_source_atom=owner.source_id,
            polygons_nm=[
                [list(map(str, p)) for p in polygon] for polygon in patch.polygons_nm
            ],
            closed_components=shape.closed_components,
            area_components=shape.area_components,
            hole_count=shape.hole_count,
        )
    return dict(schema='topomt.benchlab.footprint-topology/1', **rows)


def study_projected_boundaries() -> dict:
    """Check individual holes and their islands against analytic footprints."""
    rows = {}
    for label, path, digest, chains, expected in (
        ('ring', FOOTPRINT_RING, _RING_SHA256, 'ACDE', [(F(1, 4), 0)]),
        (
            'two_holes',
            FOOTPRINT_TWO_HOLES,
            _TWO_HOLES_SHA256,
            'ACDEFG',
            [(F(11, 128), 1), (F(3, 32), 0)],
        ),
        ('point_contact', FOOTPRINT_POINT_CONTACT, _POINT_SHA256, 'AC', []),
    ):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('A frozen projected boundary fixture has changed')
        topo = capture(path, probe=1.5)
        model = _received_model(topo.dfnd, digest)
        blocker = model.atoms[0]
        if not all(
            _squared(a.center, blocker.center) < (blocker.radius + model.probe) ** 2
            for a in model.atoms
        ):
            raise ArithmeticError(
                'The projected boundary control needs an independently dry hull'
            )
        aid = topo.declare_interface('chain_id != "B"', B)
        fid = topo.register_projected_interface(
            aid,
            axis='x',
            maximum_gap=_GAP,
            subfootprints=tuple(f'chain_id == "{c}"' for c in (*chains, 'B')),
        )
        patch = topo.get_feature_interface_patch(fid)
        boundaries = patch.get_footprint_boundaries()
        if (
            boundaries is None
            or sorted(
                (hole.area_nm2, len(hole.islands_nm)) for hole in boundaries.holes
            )
            != expected
        ):
            raise ArithmeticError(
                'The planar boundaries differ from the independent hole geometry'
            )
        rows[label] = dict(
            input_sha256=digest,
            mesh_key=patch.context.geometry_key,
            result_key=patch.context.result_key,
            covered_area_nm2=str(patch.area_nm2),
            walks_nm=[
                [list(map(str, p)) for p in walk] for walk in boundaries.walks_nm
            ],
            holes=[
                dict(
                    boundary_nm=[list(map(str, p)) for p in hole.boundary_nm],
                    islands_nm=[
                        [list(map(str, p)) for p in walk] for walk in hole.islands_nm
                    ],
                    area_nm2=str(hole.area_nm2),
                    area_squared_nm4=str(hole.area_squared_nm4),
                )
                for hole in boundaries.holes
            ],
        )
    return dict(schema='topomt.benchlab.projected-boundaries/1', **rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    option = parser.add_mutually_exclusive_group()
    option.add_argument('--footprint-gap', action='store_true')
    option.add_argument('--footprint-union', action='store_true')
    option.add_argument('--footprint-topology', action='store_true')
    option.add_argument('--footprint-boundaries', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    study = study_local_interface
    if args.footprint_gap:
        study = study_footprint_gap
    if args.footprint_union:
        study = study_footprint_union
    if args.footprint_topology:
        study = study_footprint_topology
    if args.footprint_boundaries:
        study = study_projected_boundaries
    _write(args.output, study())
