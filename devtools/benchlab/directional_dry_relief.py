"""Reproduce directional dry relief candidates on analytically known roofs."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.dry_relief_control import _model as _cube_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multisite_dry_relief import _model
from devtools.reference_validator.model import Atom, Box, Model
from devtools.reference_validator.verify.geometry import _squared
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.section_partition import face_polygon, solid_clip


def separated_roof() -> Model:
    """Return two square pyramids whose open caps are separated by a ridge."""
    bottom = [(x, y, -1) for x in (-1, 1) for y in (-1, 1)]
    rim = [(x, y, 2 - abs(x)) for x in (-1, 0, 1) for y in (-1, 1)]
    tips = [(x, 0, F(7, 4)) for x in (-F(1, 2), F(1, 2))]
    sites = [*bottom, *rim, *tips]
    return Model.from_spheres(
        sites, [4] * len(sites), F(1, 8), domain=Box((-1, -1, -1), (1, 1, 2))
    )


def _observed(model):
    topo = _capture(model)
    report = topo.discover_dry_reliefs(axis='z')
    if topo.features:
        raise ArithmeticError('Discovery must leave the feature registry unchanged')
    return report


def _row(model, report):
    return dict(
        model_sha256=model.digest,
        mesh_key=report.context.geometry_key,
        result_key=report.context.result_key,
        status=report.status,
        candidates=[
            dict(
                atom_indices=list(candidate.atom_indices),
                volume_nm3=str(candidate.volume_nm3),
                carrier_ids=[c.tetrahedron_id for c in candidate.carriers],
                split=(
                    None
                    if candidate.partition is None
                    else dict(
                        hypotheses=[
                            list(ids) for ids in candidate.partition.hypotheses
                        ],
                        overlap_nm3=str(candidate.partition.overlap_nm3),
                        unassigned_nm3=str(candidate.partition.unassigned_nm3),
                        status=candidate.partition.status,
                    )
                ),
            )
            for candidate in report.candidates
        ],
        overlaps=[
            dict(
                groups=[list(ids) for ids in overlap.atom_groups],
                volume_nm3=str(overlap.volume_nm3),
            )
            for overlap in report.overlaps
        ],
    )


def study_directional_relief() -> dict:
    """Check the separated roof, competing hypotheses and the flat control."""
    separate = separated_roof()
    witness = separate.atoms[0]
    if any(
        _squared(witness.center, atom.center) >= (witness.radius + separate.probe) ** 2
        for atom in separate.atoms
    ):
        raise ArithmeticError(
            'Expected an independent dry certificate for the separated roof'
        )
    rows = {name: _model(name) for name in ('pair', 'plateau', 'unraised')}
    observations = {name: _observed(model) for name, model in rows.items()}
    independent = _observed(separate)
    # On each side, the reference roof has a projected area of 2 nm².
    # The added tip is 1/4 nm above its plane. Integrating the pyramid
    # along z gives 2 * (1/4) / 3. The ridge keeps the open caps disjoint.
    if [(c.atom_indices, c.volume_nm3) for c in independent.candidates] != [
        ((10,), F(1, 6)),
        ((11,), F(1, 6)),
    ] or independent.overlaps:
        raise ArithmeticError(
            'Discovery differs from the two analytic, disjoint pyramids'
        )
    for name, overlap, unassigned in (
        ('pair', F(1, 54), F(14, 27)),
        ('plateau', F(0), F(2, 3)),
    ):
        (cap,) = observations[name].candidates
        if (
            cap.volume_nm3 != F(5, 6)
            or cap.partition is None
            or cap.partition.overlap_nm3 != overlap
            or cap.partition.unassigned_nm3 != unassigned
            or cap.partition.status != 'unresolved'
        ):
            raise ArithmeticError(
                'Discovery differs from the frozen competing dry relief control'
            )
    flat = observations['unraised']
    if flat.status != 'no_candidates' or flat.candidates:
        raise ArithmeticError('The unraised roof contains no directional candidates')
    return dict(
        schema='topomt.benchlab.directional-dry-relief/1',
        axis='z',
        separated=_row(separate, independent),
        **{name: _row(rows[name], result) for name, result in observations.items()},
    )


def _horizontal_bounds(candidate):
    section = ((0, 0, 4), 5)
    vertices = set()
    for carrier in candidate.carriers:
        for piece in carrier.pieces:
            faces = tuple(
                tuple(homogeneous(p) for p in ring) for ring in piece.faces_nm
            )
            vertices.update(face_polygon(solid_clip(faces, section), section))
    return tuple(
        (min(p[k] for p in vertices), max(p[k] for p in vertices)) for k in (0, 1)
    )


def _nearby_roofs():
    base = _cube_model(True)
    tip = base.atoms[-1]
    sample = Atom(tip.source_id + 1, (F(1, 2), 0, F(5, 4)), tip.radius)
    return {
        'original': base,
        'resampled': replace(base, atoms=(*base.atoms, sample)),
        'laterally_shifted': replace(
            base, atoms=(*base.atoms[:-1], replace(tip, center=(F(1, 16), 0, F(3, 2))))
        ),
        'raised': replace(
            base, atoms=(*base.atoms[:-1], replace(tip, center=(0, 0, F(25, 16))))
        ),
    }


def study_directional_sensitivity() -> dict:
    """Compare directions, coplanar resampling and dyadic tip displacements."""
    model_by_case = _nearby_roofs()
    expected = {
        'original': (F(2, 3), (F(-1, 2), F(1, 2)), (F(-1, 2), F(1, 2))),
        'resampled': (F(2, 3), (F(-1, 2), F(1, 2)), (F(-1, 2), F(1, 2))),
        'laterally_shifted': (F(2, 3), (F(-15, 32), F(17, 32)), (F(-1, 2), F(1, 2))),
        'raised': (F(3, 4), (F(-5, 9), F(5, 9)), (F(-5, 9), F(5, 9))),
    }
    rows = {}
    for name, model in model_by_case.items():
        blocker = model.atoms[8]
        if any(
            _squared(blocker.center, atom.center) >= (blocker.radius + model.probe) ** 2
            for atom in model.atoms
        ):
            raise ArithmeticError(
                'Expected an exact dry certificate on the perturbed hull'
            )
        topo = _capture(model)
        report = topo.discover_dry_reliefs(axis='z')
        (candidate,) = report.candidates
        bounds = _horizontal_bounds(candidate)
        if (candidate.volume_nm3, *bounds) != expected[name]:
            raise ArithmeticError(
                'The candidate differs from the analytic square pyramid'
            )
        rows[name] = dict(
            **_row(model, report),
            covering_source_atom=blocker.source_id,
            section_bounds_xy_nm=[list(map(str, interval)) for interval in bounds],
        )
        if name == 'original':
            side = topo.discover_dry_reliefs(axis='x')
            if side.context != report.context or side.status != 'no_candidates':
                raise ArithmeticError(
                    'The side view should have no strictly interior exposed seeds'
                )
            rows['side_view'] = _row(model, side)
    return dict(
        schema='topomt.benchlab.directional-relief-sensitivity/1',
        axial_direction='z',
        side_direction='x',
        section_z_nm='5/4',
        cases=rows,
    )


def _diagonal_roof():
    base = _cube_model(True)
    sites = [(x + z, y, z - x) for x, y, z in (a.center for a in base.atoms)]
    return Model.from_spheres(
        sites, [4] * len(sites), base.probe, domain=Box((-2, -1, -2), (2, 1, 2))
    )


def study_extent_comparison() -> dict:
    """Compare the same cap across views and displaced caps across meshes."""
    diagonal = _diagonal_roof()
    blocker = diagonal.atoms[8]
    if any(
        _squared(blocker.center, atom.center) >= (blocker.radius + diagonal.probe) ** 2
        for atom in diagonal.atoms
    ):
        raise ArithmeticError(
            'Expected an independent dry certificate for the tilted cap'
        )
    topo = _capture(diagonal)
    (along_x,) = topo.discover_dry_reliefs(axis='x').candidates
    (along_z,) = topo.discover_dry_reliefs(axis='z').candidates
    same_cap = along_x.compare_extent(along_z)
    # The transform (x, y, z) -> (x+z, y, z-x) has determinant 2.
    if same_cap.intersection_nm3 != F(4, 3) or same_cap.symmetric_difference_nm3:
        raise ArithmeticError(
            'The two qualified views differ from the same analytic cap'
        )

    models = _nearby_roofs()
    caps = {
        name: _capture(model).discover_dry_reliefs(axis='z').candidates[0]
        for name, model in models.items()
    }
    original = caps['original']
    rows = {}
    for name, intersection, change in (
        ('resampled', F(2, 3), F(0)),
        ('laterally_shifted', F(2144, 3267), F(68, 3267)),
        ('raised', F(2, 3), F(1, 12)),
    ):
        extent = original.compare_extent(caps[name])
        if (extent.intersection_nm3, extent.symmetric_difference_nm3) != (
            intersection,
            change,
        ):
            raise ArithmeticError(
                'The comparison differs from the analytic pyramid overlap'
            )
        rows[name] = dict(
            model_sha256=models[name].digest,
            mesh_key=extent.second_support.context.geometry_key,
            result_key=extent.second_support.context.result_key,
            intersection_nm3=str(extent.intersection_nm3),
            symmetric_difference_nm3=str(extent.symmetric_difference_nm3),
            first_only_nm3=str(extent.first_only_nm3),
            second_only_nm3=str(extent.second_only_nm3),
        )
    return dict(
        schema='topomt.benchlab.relief-extent-comparison/1',
        two_directions=dict(
            model_sha256=diagonal.digest,
            context_mesh_key=along_x.context.geometry_key,
            context_result_key=along_x.context.result_key,
            directions=[along_x.axis, along_z.axis],
            source_atom_indices=list(along_x.atom_indices),
            intersection_nm3=str(same_cap.intersection_nm3),
            symmetric_difference_nm3=str(same_cap.symmetric_difference_nm3),
        ),
        reference_mesh_key=original.context.geometry_key,
        reference_result_key=original.context.result_key,
        cross_mesh_comparisons=rows,
    )


def _paired_roof(steeper_left):
    left = F(1) if steeper_left else F(1, 4)
    bottom = [(x, y, -1) for x in (-1, 1) for y in (-1, 1)]
    rim = [
        (x, y, 2 - abs(x) * (left if x < 0 else F(1, 4)))
        for x in (-1, 0, 1)
        for y in (-1, 1)
    ]
    left_height = 2 - left / 2 + (F(1, 4) if steeper_left else F(1, 16))
    tips = [(-F(1, 2), 0, left_height), (F(1, 2), 0, F(31, 16))]
    sites = [(x + z, y, z - x) for x, y, z in (*bottom, *rim, *tips)]
    return Model.from_spheres(
        sites, [6] * len(sites), F(1, 8), domain=Box((-3, -1, -3), (3, 1, 3))
    )


def study_directional_matches() -> dict:
    """Compare two separated caps with symmetric and asymmetric visibility."""
    rows = {}
    for label, steeper, expected, absent in (
        ('both_views', False, [(0, 0, F(1, 12)), (1, 1, F(1, 12))], ()),
        ('steeper_left', True, [(1, 0, F(1, 12))], (0,)),
    ):
        model = _paired_roof(steeper)
        blocker = model.atoms[0]
        if any(
            _squared(blocker.center, atom.center) >= (blocker.radius + model.probe) ** 2
            for atom in model.atoms
        ):
            raise ArithmeticError(
                'Both transformed caps need an independent dry certificate'
            )
        topo = _capture(model)
        z = topo.discover_dry_reliefs(axis='z')
        x = topo.discover_dry_reliefs(axis='x')
        relation = z.compare_candidates(x)
        links = [
            (link.first_index, link.second_index, link.extents.intersection_nm3)
            for link in relation.links
        ]
        first_volumes = (F(1, 3), F(1, 12)) if steeper else (F(1, 12), F(1, 12))
        if (
            links != expected
            or tuple(c.volume_nm3 for c in z.candidates) != first_volumes
            or relation.first_without_overlap != absent
            or relation.second_without_overlap
            or len(relation.groups) != len(expected)
            or any(link.extents.symmetric_difference_nm3 for link in relation.links)
        ):
            raise ArithmeticError(
                'Directional matching differs from the two analytic caps'
            )
        rows[label] = dict(
            model_sha256=model.digest,
            mesh_key=relation.context.geometry_key,
            result_key=relation.context.result_key,
            z_source_groups=[list(c.atom_indices) for c in z.candidates],
            x_source_groups=[list(c.atom_indices) for c in x.candidates],
            z_volumes_nm3=[str(c.volume_nm3) for c in z.candidates],
            x_volumes_nm3=[str(c.volume_nm3) for c in x.candidates],
            positive_overlaps=[[i, j, str(v)] for i, j, v in links],
            only_in_z=list(relation.first_without_overlap),
        )
    return dict(schema='topomt.benchlab.directional-relief-matches/1', **rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument('--sensitivity', action='store_true')
    selection.add_argument('--comparison', action='store_true')
    selection.add_argument('--matches', action='store_true')
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    study = study_directional_relief
    if args.sensitivity:
        study = study_directional_sensitivity
    if args.comparison:
        study = study_extent_comparison
    if args.matches:
        study = study_directional_matches
    _write(args.output, study())
