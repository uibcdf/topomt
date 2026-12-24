"""Measure nonexclusive one-site relief hypotheses on a common dry hull."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.folded_dry_relief import _dry_inventory
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_atom_roles import _atlas
from devtools.benchlab.multisite_dry_relief import _model, _observe, _without
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume
from topomt.dfnd.core._homogeneous import homogeneous


def _competing(topo, model, tips):
    full, inventory = _dry_inventory(topo, model)
    atlas = _atlas(model)
    h_a, h_b = (_without(model, {site}) for site in tips)
    cuts_a, cuts_b = [
        [(p[:3], p[3] * atlas.scale) for p in h.planes] for h in (h_a, h_b)
    ]
    totals = [F(0), F(0)]
    shared = F(0)
    overlap_cells = []
    for tid, row in inventory['cells'].items():
        corners = [
            homogeneous(atlas.xyz[i]) for i in topo.dfnd.network.tetra_atoms[tid]
        ]
        shell = tuple(combinations(corners, 3))
        inside_a = _clip(shell, cuts_a)
        inside_b = _clip(shell, cuts_b)
        inside_both = _clip(inside_a, cuts_b)
        carrier_volume, vol_a, vol_b, both = (
            _faces_and_volume(faces, atlas.scale)[1]
            for faces in (shell, inside_a, inside_b, inside_both)
        )
        volume_a = carrier_volume - vol_a
        volume_b = carrier_volume - vol_b
        overlap = carrier_volume - vol_a - vol_b + both
        if not 0 <= overlap <= min(volume_a, volume_b):
            raise ArithmeticError(
                'Inclusion-exclusion returned an invalid carrier overlap'
            )
        totals[0] += volume_a
        totals[1] += volume_b
        shared += overlap
        if overlap:
            overlap_cells.append(
                dict(
                    atom_indices=row['atom_indices'],
                    tetrahedron_id=tid,
                    volume_nm3=str(overlap),
                )
            )
    if totals != [
        full.domain.geometric_volume - h.geometric_volume for h in (h_a, h_b)
    ]:
        raise ArithmeticError(
            'The carrier totals differ from independent center hull volumes'
        )
    return totals, shared, overlap_cells, inventory['result_key']


def _read(model, topo=None):
    if topo is None:
        topo = _capture(model)
    group = _observe(topo, model)
    tips = [min(group['members']), max(group['members'])]
    candidates, overlap, cells, result_key = _competing(topo, model, tips)
    joint = F(group['volume_nm3'])
    remainder = joint - (sum(candidates) - overlap)
    if remainder < 0:
        raise ArithmeticError('The individual hypotheses extend beyond the grouped cap')
    return dict(
        members=group['members'],
        tips=tips,
        joint_nm3=str(joint),
        candidate_nm3=list(map(str, candidates)),
        overlap_nm3=str(overlap),
        overlap_carriers=cells,
        outside_both_candidates_nm3=str(remainder),
        individual_partition_complete=overlap == 0 and remainder == 0,
        model_sha256=group['model_sha256'],
        result_key=result_key,
    )


def study_competition() -> dict:
    """Use known cut volumes to assess whether tip hypotheses divide a cap."""
    model = _model('pair')
    pair = _read(model)
    plateau = _read(_model('plateau'))
    # For h=(1-x)/2 on x,y >= 0 the common thickness is
    # h-(1+y)/3 for 0 <= y < 3h-1, and zero elsewhere.
    # The mirrored integral is 4 * integral_0^(1/3) (3h-1)^2/6 dx.
    if pair['overlap_nm3'] != '1/54' or plateau['overlap_nm3'] != '0':
        raise ArithmeticError(
            'Individual roof hypotheses disagree with the analytic overlaps'
        )
    remapped = _read(replace(model, atoms=model.atoms[::-1]))
    fields = (
        'members',
        'tips',
        'joint_nm3',
        'candidate_nm3',
        'overlap_nm3',
        'outside_both_candidates_nm3',
    )
    if any(pair[k] != remapped[k] for k in fields):
        raise ArithmeticError('Reordering the mesh changed the attribution volumes')
    return dict(
        schema='topomt.benchlab.competing-dry-relief/1',
        pair=pair,
        plateau=plateau,
        reversed_pair=remapped,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_competition())
