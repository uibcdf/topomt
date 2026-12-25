"""Certify one atom-center relief surrounded by wet cells and a wet control."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.dry_relief_control import BASE, INNER, TIP
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Box, Model
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw

_TIP = len(BASE) + len(INNER)


def _fixture(tip_radius: F) -> Model:
    return Model.from_spheres(
        (*BASE, *INNER, TIP),
        [F(1, 16)] * _TIP + [tip_radius],
        F(1, 8),
        domain=Box((-1, -1, -1), (1, 1, 2)),
    )


def _clear(model, witness):
    return all(
        _squared(witness, atom.center) > (atom.radius + model.probe) ** 2
        for atom in model.atoms
    )


def _incidence(inventory):
    cap_cells = {
        tid: cell
        for tid, cell in inventory['cells'].items()
        if _TIP in cell['atom_indices']
    }
    shore = [
        pid
        for pid, row in inventory['pieces'].items()
        if row['kind'] == 'shore'
        and any(side['tetrahedron_id'] in cap_cells for side in row['sides'])
    ]
    return cap_cells, shore


def study_local_relief() -> dict:
    """Compare the positive and negative registration with exact witnesses."""
    dry_model = _fixture(F(45, 32))
    wet_model = _fixture(F(1))
    dry, wet = _capture(dry_model), _capture(wet_model)
    inv, wet_inv = dry.dfnd.get_face_contacts(), wet.dfnd.get_face_contacts()
    cells, shore = _incidence(inv)
    wet_cells, _ = _incidence(wet_inv)
    (upper,) = [atom for atom in dry_model.atoms if atom.source_id == _TIP]
    atoms = {a.source_id: a for a in dry_model.atoms}
    bound = max(
        _squared(atoms[i].center, upper.center)
        for cell in cells.values()
        for i in cell['atom_indices']
    )
    # The cube and pyramid share z=1. Only tip-incident cells can
    # carry positive cap volume. The expanded tip ball covers each
    # whole carrier by convexity if it covers all of its vertices.
    if (
        bound >= (upper.radius + dry_model.probe) ** 2
        or {row['state'] for row in cells.values()} != {'dry'}
        or not shore
        or not _clear(dry_model, (F(0), F(0), -F(3, 4)))
        or not dry.dfnd.dfn.region_graph['components']
    ):
        raise ArithmeticError(
            'The dry-cap control needs dry carriers beside a wet region'
        )
    witness = (F(3, 4), F(3, 4), F(17, 16))
    x, y, z = witness
    if (
        not (1 < z < F(3, 2) and max(abs(x), abs(y)) < 1 - 2 * (z - 1))
        or not _clear(wet_model, witness)
        or all(row['state'] == 'dry' for row in wet_cells.values())
    ):
        raise ArithmeticError(
            'The second cap needs an independently free interior point'
        )

    original = tuple(dry)
    fid = dry.register_dry_relief((_TIP,), axis='z')
    cap = dry.get_feature_dry_relief(fid)
    volume = F(4) * F(1, 2) / 3
    if cap.volume_nm3 != volume or {p.tetrahedron_id for p in cap.carriers} != set(
        cells
    ):
        raise ArithmeticError(
            'The measured support differs from the exact square pyramid'
        )
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if _restore(dry).get_feature_dry_relief(fid) != cap:
            raise ArithmeticError('Saved readback changed the local relief')
    before = tuple(wet)
    negative = wet.evaluate_dry_relief((_TIP,), axis='z')
    try:
        wet.register_dry_relief((_TIP,), axis='z')
    except ValueError as exc:
        if negative.status != 'wet_carrier' or negative.status not in str(exc):
            raise
    else:
        raise ArithmeticError('Registration accepted a cap with a free interior point')
    return dict(
        schema='topomt.benchlab.local-dry-relief/1',
        probe_radius_nm=str(dry_model.probe),
        geometrical_volume_nm3=str(volume),
        tip_source_index=_TIP,
        dry_cap=dict(
            model_sha256=dry_model.digest,
            mesh_key=inv['mesh_key'],
            result_key=inv['result_key'],
            tip_radius_nm=str(upper.radius),
            farthest_carrier_vertex_squared_nm2=str(bound),
            volume_nm3=str(cap.volume_nm3),
            feature_type=dry[fid].feature_type,
            carrier_count=len(cap.carriers),
            carrier_ids=sorted(cells),
            shore_count=len(shore),
            shore_ids=sorted(shore),
            existing_features_preserved=tuple(i for i in dry if i != fid) == original,
            saved_readback=True,
        ),
        wet_cap=dict(
            model_sha256=wet_model.digest,
            mesh_key=wet_inv['mesh_key'],
            result_key=wet_inv['result_key'],
            tip_radius_nm=str(wet_model.atoms[_TIP].radius),
            status=negative.status,
            free_witness_nm=list(map(str, witness)),
            registration_rejected=True,
            existing_features_preserved=tuple(wet) == before,
        ),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_local_relief())
