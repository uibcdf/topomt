"""Read localized wall contributions for two chains in one dry bank."""

import argparse
from dataclasses import asdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import molsysmt as msm

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import (
    TIP_BOX,
    _measure,
    _portable_support,
)
from devtools.benchlab.catalog_topology import STUDIES, _received_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.limiting_contacts import _contacts
from devtools.benchlab.local_atom_roles import _identity
from devtools.benchlab.parent_shape_observations import _reference
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result

INPUT = STUDIES / 'fused_bank_participants' / 'input.pdb'
INPUT_SHA256 = '2d5e9dd351f5c4ceafaa3a411d6f987d45fc07bfa920a020acf56892b0d6ab6a'
SELECTIONS = {chain: f'chain_id == "{chain}"' for chain in ('A', 'B')}
_WRONG_SUPPORT = 'Participant evidence requires its original wet support'


def _capture(source):
    return tpm.get_topography(
        source,
        method='dfnd',
        selection='chain_id != "X"',
        structure_indices=0,
        probe_radius=puw.quantity(2.2, 'angstroms'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        workers=1,
        backend='python',
        min_size=0,
    )


def _resolve_groups(context, selections):
    # MolSysMT selection indices address the retained snapshot, while DFND
    # wall records address the original system with the excluded row present.
    snapshot = context.recover_molecular_system()
    return {
        key: sorted(
            int(context.atom_indices[i]) for i in msm.select(snapshot, selection=expr)
        )
        for key, expr in selections.items()
    }


def _contributions(groups, indices):
    return {
        key: sorted(set(members).intersection(indices))
        for key, members in groups.items()
    }


def _local(topo, parent, model, support, box, selections):
    if _identity(topo, parent, model) != support:
        raise ValueError(_WRONG_SUPPORT)
    members = _resolve_groups(topo.input_context, selections)
    if len(members) != 2 or any(not ids for ids in members.values()):
        raise ValueError('This trial requires two nonempty captured selections')
    report = topo.get_feature_atom_contacts(parent)
    (piece,) = _measure(model, topo, box)
    if piece['component_id'] != report['component_id']:
        raise ArithmeticError('The clipped wall has a different wet owner')
    contributions = _contributions(members, piece['wall_atom_indices'])
    status = (
        'supported_wall_contributions'
        if all(contributions.values())
        else 'insufficient_local_wall_evidence'
    )
    return dict(
        local_status=status,
        groups=members,
        wall_by_chain=_contributions(members, report['wall_atom_indices']),
        local_wall_by_chain=contributions,
        local_contacts=piece['contacts'],
        box_nm=[list(map(str, p)) for p in (box.lower, box.upper)],
    )


def _reject_support(topo, parent, model, support, *, reason=_WRONG_SUPPORT):
    try:
        _local(topo, parent, model, support, TIP_BOX, SELECTIONS)
    except ValueError as exc:
        if str(exc) == reason:
            return True
        raise
    raise ArithmeticError(
        'A mismatched relation endpoint reused the localized evidence'
    )


def study_participants() -> dict:
    """Compare native banks and captured molecular wall roles on one pocket."""
    digest = sha256(INPUT.read_bytes()).hexdigest()
    if digest != INPUT_SHA256:
        raise ValueError('The fused-bank input differs from the checked PDB')
    source = msm.convert(str(INPUT), to_form='molsysmt.MolSys')
    topo = _capture(source)
    model = _received_model(topo.dfnd, digest).with_center_hull()
    (pocket,) = topo.get_features(by='type', value='pocket')
    parent = pocket.feature_id
    (opening,) = topo.children_of(parent)
    support = _identity(topo, parent, model)
    opening_ref = _reference(topo, opening.feature_id, 'probe_center_opening')
    snapshot = topo.to_records()
    banks = [sorted(bank.atom_indices) for bank in topo.dfnd.dfn.components.dry]
    groups = {
        key: list(map(int, msm.select(source, selection=selection)))
        for key, selection in SELECTIONS.items()
    }
    if (
        len(banks) != 1
        or not all(set(ids).intersection(banks[0]) for ids in groups.values())
        or pocket.is_interface
    ):
        raise ArithmeticError('The fused dry-bank control lost its intended geometry')

    full = topo.get_feature_atom_contacts(parent)
    independent = _contacts(model, topo.dfnd)
    if {
        i
        for (cid, i), row in independent.items()
        if cid == full['component_id'] and row['kind'] == 'patch'
    } != set(full['wall_atom_indices']):
        raise ArithmeticError(
            'The independently checked wall disagrees with the captured pocket'
        )

    local = _local(topo, parent, model, support, TIP_BOX, SELECTIONS)
    if local['groups'] != groups:
        raise ArithmeticError(
            'Captured participant selections lost their original source rows'
        )
    # The terminal B atom contributes to the whole pocket above the box.
    restricted = {**SELECTIONS, 'B': 'chain_id == "B" and group_id == 2'}
    negative = _local(topo, parent, model, support, TIP_BOX, restricted)
    if negative['wall_by_chain']['B'] != [4] or negative['local_wall_by_chain']['B']:
        raise ArithmeticError(
            'The negative participant control lost its whole-versus-local contrast'
        )

    saved, saved_ref, saved_box = _restore((topo, support, TIP_BOX))
    saved.rename_feature(parent, 'surface-pocket')
    saved.rename_feature(opening.feature_id, 'surface-opening')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        restored = _local(
            saved, 'surface-pocket', model, saved_ref, saved_box, SELECTIONS
        )
    if (
        restored != local
        or _reference(saved, 'surface-opening', 'probe_center_opening') != opening_ref
    ):
        raise ArithmeticError('The saved source or local wall relationship changed')

    new = _capture(source)
    if (
        new.get_feature_spatial_support(parent).context.result_key
        != topo.get_feature_spatial_support(parent).context.result_key
    ):
        raise ArithmeticError(
            'The two occurrences must have identical calculation keys'
        )
    query = topo.dfnd.dfn.query.replace(probe_radius=F(7, 32))
    net = topo.dfnd.network
    raw = net.get_topography(query=query, min_size=0, workers=1, backend='python')
    reprobed = _topography_from_dfnd_result(source, net, raw)
    (another,) = reprobed.get_features(by='type', value='pocket')
    reprobe_model = _received_model(
        getattr(reprobed, 'dfnd'), digest
    ).with_center_hull()
    changed = _identity(reprobed, another.feature_id, reprobe_model)['context']
    if (
        changed['source_id'] != support['context']['source_id']
        or changed['result_key'] == support['context']['result_key']
    ):
        raise ArithmeticError('The reprobe must reuse the input with a new result')
    # Supply the correct new atom/radius model. Membership still belongs to
    # the old probe result, even though its source occurrence was retained.
    endpoint_checks = dict(
        saved_and_renamed=True,
        opening_rejected=_reject_support(
            topo,
            opening.feature_id,
            model,
            support,
            reason=f'Expected a captured probe-center region for {opening.feature_id}',
        ),
        new_occurrence_rejected=_reject_support(new, parent, model, support),
        different_probe_rejected=_reject_support(
            reprobed, another.feature_id, reprobe_model, support
        ),
    )
    if snapshot != topo.to_records():
        raise ArithmeticError(
            'Reading participant evidence changed the registered features'
        )
    return dict(
        schema='topomt.benchlab.fused-bank-participants/1',
        input_sha256=digest,
        model_sha256=model.digest,
        source_atom_indices=list(map(int, topo.input_context.atom_indices)),
        dry_banks=banks,
        native_bank_interface_flag=pocket.is_interface,
        wet_family=pocket.feature_type,
        parent_support=_portable_support(support),
        opening_support=_portable_support(asdict(opening_ref)),
        participant_selections=SELECTIONS,
        **local,
        endpoint_checks=endpoint_checks,
        unrepresented_endpoint_status=negative['local_status'],
        unrepresented_endpoint=negative,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_participants())
