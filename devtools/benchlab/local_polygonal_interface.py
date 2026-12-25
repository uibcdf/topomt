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


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_local_interface())
