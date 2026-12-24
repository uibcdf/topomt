"""Bind qualified dry relief hypotheses to their original Topography capture."""

from dataclasses import dataclass
from fractions import Fraction as F
from typing import Literal

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.competing_dry_relief import _read
from devtools.benchlab.multisite_dry_relief import _model
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw
from topomt.topography.spatial_support import SpatialContext


@dataclass(frozen=True, slots=True)
class DryReliefAdmission:
    """Measured group and individual hypotheses on one dry result."""

    context: SpatialContext
    group_source_atom_indices: tuple[int, ...]
    group_volume_nm3: F
    individual_hypotheses: tuple[tuple[int, F], ...]
    overlap_nm3: F
    overlap_carriers_nm3: tuple[tuple[int, tuple[int, ...], F], ...]
    unassigned_nm3: F
    individual_status: Literal['unresolved', 'complete_fixed_partition']


def _context(topo):
    data = topo.dfnd
    inventory = data.get_face_contacts()
    source = topo.input_context
    return SpatialContext(
        source.source_id,
        source.structure_index,
        inventory['mesh_key'],
        inventory['result_key'],
        inventory['probe_radius_nm'],
    )


def _bind(topo: tpm.Topography, evidence: DryReliefAdmission) -> DryReliefAdmission:
    if evidence.context != _context(topo):
        raise ValueError('Dry relief evidence belongs to a different capture or query.')
    return evidence


def study_admission() -> dict:
    """Read a dry group and its unresolved alternatives on a retained capture."""
    model = _model('pair')
    topo = _capture(model)
    control = _read(model, topo)
    context = _context(topo)
    if context.result_key != control['result_key']:
        raise ArithmeticError('The verified dry hypotheses have another result key.')
    admission = DryReliefAdmission(
        context=context,
        group_source_atom_indices=tuple(control['members']),
        group_volume_nm3=F(control['joint_nm3']),
        individual_hypotheses=tuple(
            (i, F(v))
            for i, v in zip(control['tips'], control['candidate_nm3'], strict=True)
        ),
        overlap_nm3=F(control['overlap_nm3']),
        overlap_carriers_nm3=tuple(
            (row['tetrahedron_id'], tuple(row['atom_indices']), F(row['volume_nm3']))
            for row in control['overlap_carriers']
        ),
        unassigned_nm3=F(control['outside_both_candidates_nm3']),
        individual_status=(
            'complete_fixed_partition'
            if control['individual_partition_complete']
            else 'unresolved'
        ),
    )
    if sum(row[2] for row in admission.overlap_carriers_nm3) != admission.overlap_nm3:
        raise ArithmeticError('Dry overlap lost its measured carrier contributions.')
    saved, evidence = _restore((topo, admission))
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if _bind(saved, evidence) != _bind(topo, admission):
            raise ArithmeticError(
                'Saved dry alternatives changed their certified scope.'
            )
    fresh = _capture(model)
    if _context(fresh).result_key != context.result_key:
        raise ArithmeticError(
            'The independent occurrence must repeat the same numerical result.'
        )
    try:
        _bind(fresh, admission)
    except ValueError as exc:
        if str(exc) != 'Dry relief evidence belongs to a different capture or query.':
            raise
    else:
        raise ArithmeticError('Dry alternatives were accepted on a foreign occurrence.')
    return dict(
        group_volume_nm3=str(admission.group_volume_nm3),
        individual_status=admission.individual_status,
        overlap_nm3=str(admission.overlap_nm3),
        unassigned_nm3=str(admission.unassigned_nm3),
        foreign_capture_rejected=True,
        saved_evidence_preserved=True,
    )
