"""Qualify a molecular distance criterion with and without a wet parent."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import isclose, prod
from pathlib import Path

import molsysmt as msm

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import TIP_BOX
from devtools.benchlab.catalog_topology import STUDIES, _received_model
from devtools.benchlab.fused_bank_participants import (
    INPUT as FUSED_INPUT,
)
from devtools.benchlab.fused_bank_participants import (
    SELECTIONS,
    _local,
    _resolve_groups,
)
from devtools.benchlab.fused_bank_participants import (
    _capture as _fused_capture,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_atom_roles import _identity
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.verify.geometry import _squared
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result

INPUT = STUDIES / 'contact_only_interface' / 'input.pdb'
INPUT_SHA256 = 'faa718fc1b8fc1e3e9173e135e70972721f450b87b2805dae17d642ffc7dc215'
CUTOFF = F(3, 8)
_SCOPE_ERROR = 'Molecular contact evidence requires its captured occurrence and frame'
_GROUP_ERROR = 'This cross-contact trial requires two disjoint nonempty selections'


def _contact_capture(system, frame):
    return tpm.get_topography(
        system,
        method='dfnd',
        selection='chain_id != "X"',
        structure_indices=frame,
        probe_radius=puw.quantity(F(3, 8), 'nm'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        workers=1,
        backend='python',
        min_size=0,
    )


def _scope(context):
    return context.source_id, context.structure_index


def _measure_pairs(topo, occurrence, selections):
    context = topo.input_context
    if context is None or _scope(context) != occurrence:
        raise ValueError(_SCOPE_ERROR)
    groups = _resolve_groups(context, selections)
    if len(groups) != 2:
        raise ValueError(_GROUP_ERROR)
    left, right = groups.values()
    if not left or not right or set(left).intersection(right):
        raise ValueError(_GROUP_ERROR)
    local_a, local_b = (
        context.local_atom_indices(axis, source_id=occurrence[0])
        for axis in (left, right)
    )
    system = context.recover_molecular_system()
    distances = puw.get_value(
        msm.structure.get_distances(
            system,
            selection=local_a,
            selection_2=local_b,
            structure_indices=0,
            pbc=False,
            use_gpu=False,
            num_threads=1,
        ),
        to_unit='nm',
    )[0]
    xyz = [
        tuple(map(F, row)) for row in puw.get_value(context.coordinates, to_unit='nm')
    ]
    pairs = []
    minimum = None
    for row, (a, index_a) in enumerate(zip(left, local_a, strict=True)):
        for col, (b, index_b) in enumerate(zip(right, local_b, strict=True)):
            first, second = xyz[index_a], xyz[index_b]
            d2 = _squared(first, second)
            if not isclose(
                float(distances[row, col]) ** 2, float(d2), rel_tol=1e-12, abs_tol=1e-14
            ):
                raise ArithmeticError(
                    'MolSysMT distances and exact captured coordinates disagree'
                )
            minimum = d2 if minimum is None else min(minimum, d2)
            if d2 <= CUTOFF**2:
                pairs.append(
                    dict(
                        source_atom_indices=[a, b],
                        distance_squared_nm2=str(d2),
                        midpoint_nm=[
                            str((x + y) / 2) for x, y in zip(first, second, strict=True)
                        ],
                    )
                )
    return dict(
        frame_index=context.structure_index,
        participant_source_indices=groups,
        minimum_squared_nm2=str(minimum),
        criterion_status='met' if pairs else 'not_met',
        pairs=pairs,
    )


def _check_dry(topo, digest):
    data = topo.dfnd
    model = _received_model(data, digest).with_center_hull()
    axes = [sorted(set(a)) for a in zip(*(p.center for p in model.atoms), strict=True)]
    if any(len(axis) != 2 for axis in axes) or len(
        {a.center for a in model.atoms}
    ) != prod(map(len, axes)):
        raise ValueError('Expected all eight corners of the analytic dry control')
    # In each nearest-corner octant the farthest point is the box center.
    reach2 = sum(((upper - lower) / 2) ** 2 for lower, upper in axes)
    blocked2 = min((atom.radius + model.probe) ** 2 for atom in model.atoms)
    graph = data.dfn.region_graph
    if (
        reach2 >= blocked2
        or len(topo)
        or graph['components']
        or graph['openings']
        or len(data.dfn.components.dry) != 1
    ):
        raise ArithmeticError(
            'The covered box does not reproduce one dry bank and no wet features'
        )
    inventory = data.get_face_contacts()
    if any(c['state'] != 'dry' for c in inventory['cells'].values()):
        raise ArithmeticError(
            'The analytic coverage and native carrier states disagree'
        )
    return dict(
        n_wet_features=len(topo),
        dry_banks=len(data.dfn.components.dry),
        coverage_margin_squared_nm2=str(blocked2 - reach2),
        mesh_key=inventory['mesh_key'],
        result_key=inventory['result_key'],
    )


def _reject(topo, occurrence, selections, reason):
    try:
        _measure_pairs(topo, occurrence, selections)
    except ValueError as error:
        if str(error) == reason:
            return True
        raise
    raise ArithmeticError(
        'An invalid contact reference accepted the localized evidence'
    )


def _check_readback(source, topo, occurrence, evidence, other):
    saved, ref = _restore((topo, occurrence))
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        if _measure_pairs(saved, ref, SELECTIONS) != evidence:
            raise ArithmeticError('Saved contact evidence changed after unit readback')

    independent = _contact_capture(source, 0)
    if (
        independent.dfnd.dfn.parameters['result_key']
        != topo.dfnd.dfn.parameters['result_key']
    ):
        raise ArithmeticError(
            'The independent occurrence must have the same calculation key'
        )
    data = topo.dfnd
    net = data.network
    query = data.dfn.query.replace(probe_radius=F(7, 16))
    raw = net.get_topography(query=query, min_size=0, workers=1, backend='python')
    reprobe = _topography_from_dfnd_result(source, net, raw)
    if (
        getattr(reprobe, 'dfnd').dfn.parameters['result_key']
        == data.dfn.parameters['result_key']
        or _measure_pairs(reprobe, occurrence, SELECTIONS) != evidence
    ):
        raise ArithmeticError(
            'Changing only the probe changed the molecular distance evidence'
        )
    return dict(
        saved_units_preserved=True,
        independent_occurrence_rejected=_reject(
            independent, occurrence, SELECTIONS, _SCOPE_ERROR
        ),
        different_frame_rejected=_reject(other, occurrence, SELECTIONS, _SCOPE_ERROR),
        overlapping_participants_rejected=_reject(
            topo,
            occurrence,
            {'A': SELECTIONS['A'], 'B': SELECTIONS['A']},
            _GROUP_ERROR,
        ),
        same_occurrence_reprobe_preserved=True,
    )


def _fused():
    source = msm.convert(str(FUSED_INPUT), to_form='molsysmt.MolSys')
    topo = _fused_capture(source)
    digest = sha256(FUSED_INPUT.read_bytes()).hexdigest()
    model = _received_model(topo.dfnd, digest).with_center_hull()
    (pocket,) = topo.get_features(by='type', value='pocket')
    parent = pocket.feature_id
    support = _identity(topo, parent, model)
    occurrence = _scope(topo.input_context)
    restricted = {**SELECTIONS, 'B': 'chain_id == "B" and group_id == 2'}
    return dict(
        **_measure_pairs(topo, occurrence, SELECTIONS),
        wet_wall=_local(topo, parent, model, support, TIP_BOX, SELECTIONS),
        dry_banks=len(topo.dfnd.dfn.components.dry),
        model_sha256=model.digest,
        restricted_participant=dict(
            **_measure_pairs(topo, occurrence, restricted),
            wet_wall=_local(topo, parent, model, support, TIP_BOX, restricted),
        ),
    )


def study_contacts() -> dict:
    """Replay the same molecular pair criterion on contact-only and fused-bank cases."""
    digest = sha256(INPUT.read_bytes()).hexdigest()
    if digest != INPUT_SHA256:
        raise ValueError('The contact-only PDB differs from the checked source')
    source = msm.convert(str(INPUT), to_form='molsysmt.MolSys')
    captures = [_contact_capture(source, frame) for frame in range(3)]
    occurrences = [_scope(topo.input_context) for topo in captures]
    evidence = [
        _measure_pairs(topo, identity, SELECTIONS)
        for topo, identity in zip(captures, occurrences, strict=True)
    ]
    return dict(
        schema='topomt.benchlab.contact-only-interface/1',
        source_sha256=digest,
        participant_selections=SELECTIONS,
        criterion=dict(name='inclusive_cartesian_distance', cutoff_nm=str(CUTOFF)),
        contact_only_frames=[
            dict(**pairs, **_check_dry(topo, digest))
            for pairs, topo in zip(evidence, captures, strict=True)
        ],
        capture_checks=_check_readback(
            source, captures[0], occurrences[0], evidence[0], captures[1]
        ),
        fused_bank=_fused(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_contacts())
