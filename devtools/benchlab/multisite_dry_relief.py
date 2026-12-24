"""Qualify connected relief over a folded rim, including coplanar tip sites."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.folded_dry_relief import (
    _dry_inventory,
    _fixture,
    _outside_support,
    _projection_interior,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_atom_roles import _atlas
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.polytope import _evaluate
from topomt import pyunitwizard as puw
from topomt.dfnd.core.probe_regions import Partition, cross, sub


def _model(case):
    baseline = _fixture('unraised')
    ys = (-F(1, 2), F(1, 2)) if case == 'pair' else (-F(1, 2), F(0), F(1, 2))
    height = F(1) if case == 'unraised' else F(3, 2)
    sites = [a.center for a in baseline.atoms[:-1]] + [(0, y, height) for y in ys]
    return Model.from_spheres(
        sites, [2] * len(sites), baseline.probe, domain=baseline.domain
    )


def _roof_groups(raised, faces):
    groups = Partition(sorted(raised))
    for face in faces:
        members = raised.intersection(face['sides'][0]['atom_indices'])
        for a, b in combinations(sorted(members), 2):
            groups.join(a, b)
    return sorted(sorted(group) for group in groups.groups())


def _without(model, removed):
    atoms = tuple(a for a in model.atoms if a.source_id not in removed)
    return replace(model, atoms=atoms).with_center_hull().domain


def _observe(topo, model):
    full, inventory = _dry_inventory(topo, model)
    roof = [p for p in full.domain.planes if p[2] > 0]
    all_centers = [a.center for a in model.atoms]
    interior = [
        a
        for a in model.atoms
        if _projection_interior(all_centers, a.center)
        and any(_evaluate(p, a.center) == 0 for p in roof)
    ]
    rim = _without(model, {a.source_id for a in interior})
    raised = {
        a.source_id
        for a in interior
        if any(p[2] > 0 and _evaluate(p, a.center) > 0 for p in rim.planes)
    }
    faces = [row for row in inventory['pieces'].values() if row['kind'] == 'dry_hull']
    groups = _roof_groups(raised, faces)
    identity = dict(
        mesh_key=inventory['mesh_key'],
        result_key=inventory['result_key'],
        model_sha256=full.digest,
    )
    if len(groups) != 1:
        status = 'no_relief' if not groups else 'unresolved_multiple_groups'
        return dict(status=status, groups=groups, **identity)

    (members,) = groups
    outer_sites = {a.source_id: a.center for a in model.atoms if a.source_id in members}
    reference = _without(model, set(members))
    planes = [
        p
        for p in reference.planes
        if any(_evaluate(p, xyz) > 0 for xyz in outer_sites.values())
    ]
    if not planes or any(p[2] <= 0 for p in planes):
        raise ArithmeticError('The removed group does not define upper exposed relief')
    atlas = _atlas(model)
    carriers, measured = _outside_support(
        topo.dfnd,
        atlas,
        inventory['cells'],
        [(p[:3], p[3] * atlas.scale) for p in planes],
    )
    full_volume = full.domain.geometric_volume
    exact = full_volume - reference.geometric_volume
    if measured <= 0 or exact != measured:
        raise ArithmeticError(
            'Clipped dry extent differs from the independent hull difference'
        )

    exposed = [f for f in faces if raised.intersection(f['sides'][0]['atom_indices'])]
    area = F(0)
    for face in exposed:
        a, b, c = [point(list(map(F, v))) for v in face['polygon_nm']]
        area += abs(cross(sub(b, a), sub(c, a))[2]) / 2
    return dict(
        status='localized',
        groups=groups,
        members=members,
        reference_support_planes=[list(p) for p in planes],
        reference_height_nm={
            str(i): str(max(_evaluate(p, xyz) / p[2] for p in planes))
            for i, xyz in outer_sites.items()
        },
        leave_one_out_loss_nm3={
            str(i): str(full_volume - _without(model, {i}).geometric_volume)
            for i in members
        },
        volume_nm3=str(exact),
        projected_footprint_nm2=str(area),
        retained_dry_carriers=carriers,
        exposed_face_count=len(exposed),
        **identity,
    )


def study_multisite() -> dict:
    """Measure the common cap of two tips and a plateau with a coplanar middle."""
    empty = _model('unraised')
    unraised = _observe(_capture(empty), empty)
    if unraised['status'] != 'no_relief':
        raise ArithmeticError('The unraised folded control has a reported cap')
    model = _model('pair')
    pair = _observe(_capture(model), model)
    model = _model('plateau')
    plateau = _observe(_capture(model), model)
    for row in (pair, plateau):
        # On either half, let h=(1-|x|)/2. Integrating min(h, 1-|y|)
        # first over y in [-1,1] gives 2h-h² and then 5/12 per half.
        if row.get('volume_nm3') != '5/6' or row['projected_footprint_nm2'] != '4':
            raise ArithmeticError('Group extent differs from the folded-roof integral')
    remapped = replace(model, atoms=model.atoms[::-1])
    new = _capture(remapped)
    reversed_row = _observe(new, remapped)
    physical = (
        'members',
        'reference_support_planes',
        'volume_nm3',
        'projected_footprint_nm2',
    )
    if any(reversed_row[key] != plateau[key] for key in physical):
        raise ArithmeticError('Reversing the mesh changed the physical relief')
    saved = _restore(new)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if (
            saved.input_context.source_id != new.input_context.source_id
            or list(map(int, saved.input_context.atom_indices))
            != [a.source_id for a in remapped.atoms]
            or _observe(saved, remapped) != reversed_row
        ):
            raise ArithmeticError('Saved readback lost the remapped dry extent')
    return dict(
        schema='topomt.benchlab.multisite-dry-relief/1',
        unraised=unraised,
        pair=pair,
        plateau=plateau,
        reversed_plateau=reversed_row,
        reversed_and_restored=True,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_multisite())
