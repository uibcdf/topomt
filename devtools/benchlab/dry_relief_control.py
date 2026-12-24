"""Measure dry relief above a known plane and distinguish a buried cell."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_atom_roles import _atlas
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume
from devtools.reference_validator.model import Box, Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import _squared, volume
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.probe_regions import cross, sub

BASE = tuple(product((-1, 1), repeat=3))
INNER = tuple(tuple(F(x, 8) for x in p) for p in BASE if prod(p) > 0)
TIP = (0, 0, F(3, 2))


def _model(raised):
    sites = (*BASE, *INNER, TIP) if raised else (*BASE, *INNER)
    model = Model.from_spheres(
        sites, [2] * len(sites), F(1, 8), domain=Box((-1, -1, -1), (1, 1, 2))
    )
    blocker = model.atoms[8]
    if any(
        _squared(atom.center, blocker.center) >= (blocker.radius + model.probe) ** 2
        for atom in model.atoms
    ):
        raise ArithmeticError('The known blocker fails to cover the center hull')
    return model


def _read(raised):
    model = _model(raised)
    topo = _capture(model)
    data = topo.dfnd
    inventory = data.get_face_contacts()
    ids = {tid for tid, row in inventory['cells'].items() if row['state'] == 'dry'}
    owned = [tid for bank in data.dfn.components.dry for tid in bank.node_indices]
    if ids != set(owned) or len(owned) != len(ids) or len(data.dfn.components.dry) != 1:
        raise ArithmeticError('The native dry bank does not cover the known dry hull')
    if any(row['state'] != 'dry' for row in inventory['cells'].values()):
        raise ArithmeticError('A covered full-dimensional carrier has a free region')

    # Clip by z >= 1. The comparison uses a fixed baseline, referenced to the
    # unraised cube and independent of either capture's choice of tetrahedra.
    atlas = _atlas(model)
    cap = 0, 0, -1
    cut = (cap, -atlas.scale)
    above = F(0)
    buried = None
    for tid in sorted(ids):
        indices = tuple(map(int, data.network.tetra_atoms[tid]))
        vertices = tuple(model.atoms[i].center for i in indices)
        shell = list(combinations([homogeneous(atlas.xyz[i]) for i in indices], 3))
        above += _faces_and_volume(_clip(shell, [cut]), atlas.scale)[1]
        if set(vertices) == set(INNER):
            buried = tid, volume(Tetrahedron(vertices))
    expected = F(2, 3) if raised else F(0)
    if above != expected or buried is None:
        raise ArithmeticError(
            'The dry subdivision does not reproduce the analytic relief'
        )

    tid, inner_volume = buried
    neighbors = set()
    shared_faces = set()
    hull_faces = 0
    exposed_faces = []
    for row in inventory['pieces'].values():
        sides = {s['tetrahedron_id'] for s in row['sides']}
        corners = [point(list(map(F, p))) for p in row['polygon_nm']]
        if tid in sides:
            hull_faces += int(row['kind'] == 'dry_hull')
            if row['kind'] == 'dry_dry':
                neighbors.update(sides - {tid})
        if row['kind'] == 'dry_dry':
            a, b, c = corners
            if len(sides) != 2 or not any(cross(sub(b, a), sub(c, a))):
                raise ArithmeticError('A dry edge lacks a positive-area shared face')
            shared_faces.add(tuple(sorted(sides)))
        if row['kind'] == 'dry_hull' and TIP in corners:
            exposed_faces.append(corners)
    if hull_faces or len(neighbors) != 4 or inner_volume != F(1, 192):
        raise ArithmeticError(
            'The known buried carrier is misrepresented by the dry inventory'
        )
    edges = {
        tuple(sorted((edge['source_tetrahedron_id'], edge['target_tetrahedron_id'])))
        for bank in data.dfn.components.dry
        for edge in bank.raw_record['dry_edges']
    }
    if edges != shared_faces:
        raise ArithmeticError('Dry edges differ from the positive-area face inventory')
    projected = sum(
        abs(cross(sub(b, a), sub(c, a))[2]) / 2 for a, b, c in exposed_faces
    )
    if (len(exposed_faces), projected) != ((4, 4) if raised else (0, 0)):
        raise ArithmeticError(
            'The protrusion does not have the analytic exposed footprint'
        )
    return dict(
        model_sha256=model.digest,
        source_sha256=model.source_sha256,
        mesh_key=inventory['mesh_key'],
        result_key=inventory['result_key'],
        volume_nm3=str(above),
        height_nm=str(F(1, 2) if raised else F(0)),
        exposure_faces=len(exposed_faces),
        dry_cells=len(ids),
        dry_edges=len(edges),
        projected_footprint_nm2=str(projected),
        buried=dict(
            volume_nm3=str(inner_volume),
            hull_faces=hull_faces,
            dry_face_neighbors=len(neighbors),
        ),
    )


def study_dry() -> dict:
    """Compare a raised dry cap with a matched flat baseline and buried carrier."""
    raised = _read(True)
    return dict(
        schema='topomt.benchlab.dry-relief/1',
        raised=raised,
        unraised=_read(False),
        buried=raised['buried'],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_dry())
