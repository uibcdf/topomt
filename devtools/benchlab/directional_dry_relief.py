"""Reproduce directional dry relief candidates on analytically known roofs."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.multisite_dry_relief import _model
from devtools.reference_validator.model import Box, Model
from devtools.reference_validator.verify.geometry import _squared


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


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_directional_relief())
