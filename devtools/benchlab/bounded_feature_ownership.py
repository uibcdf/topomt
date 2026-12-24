"""Distinguish wet feature ownership, contact ranks and participant roles."""

import argparse
from collections import defaultdict
from dataclasses import asdict, replace
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path

import topomt as tpm
from devtools.benchlab.catalog_topology import _received_model
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.limiting_contacts import _KINDS, _local_contacts
from devtools.benchlab.local_atom_roles import (
    _atlas,
    _contacts_by_owner,
    _identity,
    _partition,
    _vertices,
)
from devtools.benchlab.parent_shape_observations import _reference
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume
from devtools.benchlab.shore_bounds import _checked_local
from devtools.benchlab.well_collar import build_network
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Box, Model, decode_point, point
from devtools.reference_validator.power_contracts import bounding_box
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.section_partition import _Side

GATE_SHA256 = '643643ccbb4820cbc4e7f19e4b226bba1bad420ffeef06893d37188fd0fe8132'
OUTER = Box((-F(17, 32), -F(1, 32), -F(1, 8)), (F(17, 32), F(1, 32), F(1, 8)))
INNER = replace(
    OUTER, lower=(-F(1, 4), *OUTER.lower[1:]), upper=(F(1, 4), *OUTER.upper[1:])
)
BLOCKED = replace(
    OUTER, lower=(-F(1, 16), *OUTER.lower[1:]), upper=(F(1, 16), *OUTER.upper[1:])
)
TIP_BOX = Box((-F(1, 16), -F(1, 16), F(7, 32)), (F(1, 16), F(1, 16), F(9, 32)))
BELT_BOX = Box((-F(1, 16), F(1, 8), F(1, 8)), (F(1, 16), F(7, 32), F(7, 32)))


def _capture(model):
    network = build_network(model)
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        backend='python',
        workers=1,
        min_size=0,
    )
    return _topography_from_dfnd_result(None, network, raw)


def _gates():
    path = tpm.systems['separated_gates']['separated_gates.pdb']
    digest = sha256(path.read_bytes()).hexdigest()
    if digest != GATE_SHA256:
        raise ValueError('Changed six-atom source')
    topo = tpm.get_topography(
        str(path),
        method='dfnd',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        backend='python',
        workers=1,
    )
    return _received_model(topo.dfnd, digest).with_center_hull()


def _small_model(xyz, radii, probe):
    unit = F(1, 16)
    return Model.from_spheres(
        [[v * unit for v in p] for p in xyz],
        [r * unit for r in radii],
        probe * unit,
        domain=Box((-1, -1, -1), (1, 1, 1)),
    ).with_center_hull()


def _verify_regions(model, box, atlas, side):
    # Rebuild the box from all source balls independently of the Delaunay mesh.
    local, _, checked, cells = _checked_local(model, box)
    labels = {
        decode_point(checked['nodes'][i]): r['region_id']
        for r in checked['regions']
        for i in r['node_ids']
    }
    native_groups = {
        frozenset(point([F(x, v[3] * atlas.scale) for x in v[:3]]) for v in group)
        for group in side.groups
    }
    by_label: dict[str, set] = defaultdict(set)
    for p, label in labels.items():
        by_label[label].add(p)
    if native_groups != {frozenset(group) for group in by_label.values()}:
        raise ArithmeticError(
            'The independently checked box disagrees with native connectivity'
        )
    dimensions = {
        side.locate(tuple(x * atlas.scale for x in min(group))): {
            i: _KINDS.index(r['kind']) - 1
            for i, r in _local_contacts((local, cells, labels), label).items()
        }
        for label, group in by_label.items()
    }
    return dimensions


def _carriers(data, atlas, cells, side, owner):
    # Test every nonflat carrier on this small mesh, retaining all free labels.
    carriers: dict[int, list[int]] = defaultdict(list)
    for tid, simplex in enumerate(data.network.tetra_atoms):
        ids = tuple(map(int, simplex))
        planes = list(atlas.planes(ids).values())
        if not planes:
            continue
        selected = set()
        for site, raw, _, _ in cells:
            if not _faces_and_volume(clipped := _clip(raw, planes), atlas.scale)[1]:
                continue
            for p in _vertices(clipped):
                if atlas.power(p, site) <= 0:
                    continue
                found = owner(p)
                if tid not in found['tetrahedron_ids'] or not set(
                    found['region_ids']
                ) & set(data.dfn.region_graph['cells'][tid]['region_ids']):
                    raise ArithmeticError(
                        'The free point has no incident native region in this carrier'
                    )
                selected.add(side.locate(p, site))
        for label in sorted(selected):
            carriers[label].append(tid)
    return carriers


def _measure(model, topo, box, *, check_carriers=False):
    atlas = _atlas(model)
    _, cells, candidates = _partition(model, atlas, box)
    side = _Side(atlas, ((i, raw) for i, raw, _, _ in cells))
    independent = _verify_regions(model, box, atlas, side)
    data = topo.dfnd
    lookup = _AnchorLookup(data, data.dfn.region_graph, atlas)

    @cache
    def owner(p):
        hit = lookup.locate(tuple(F(x, atlas.scale) for x in p))
        if hit['fit'] != 'free' or hit['component_id'] is None:
            raise ArithmeticError(
                'The DFND graph cannot locate a certified free box point'
            )
        return hit

    by_component = {}
    for label, group in enumerate(side.groups):
        owners = {
            owner(tuple(F(x, v[3]) for x in v[:3]))['component_id'] for v in group
        }
        if len(owners) != 1:
            raise ArithmeticError(
                'One certified box piece crosses distinct native owners'
            )
        by_component[label] = owners.pop()
    contacts = _contacts_by_owner(model, atlas, box, cells, candidates, side.locate)
    if {
        i: {a: c['dimension'] for a, c in r.items()} for i, r in contacts.items()
    } != independent:
        raise ArithmeticError(
            'Independent and native contact dimensions disagree on the box'
        )
    carriers = _carriers(data, atlas, cells, side, owner) if check_carriers else {}
    return [
        dict(
            witness_nm=[
                str(F(x, side.groups[i][0][3] * atlas.scale))
                for x in side.groups[i][0][:3]
            ],
            component_id=by_component[i],
            wall_atom_indices=sorted(a for a, c in r.items() if c['dimension'] == 2),
            contacts=dict(sorted(r.items())),
            carrier_ids=carriers.get(i, []),
        )
        for i, r in sorted(contacts.items())
    ]


def _receive_evidence(topo, fid, model, support, mouth_support, evidence):
    if _identity(topo, fid, model) != support:
        raise ValueError('The local evidence has a different original parent')
    (mouth,) = topo.children_of(fid)
    if (
        asdict(_reference(topo, mouth.feature_id, 'probe_center_opening'))
        != mouth_support
    ):
        raise ValueError('The local evidence has a different original opening')
    box, expected = evidence
    (current,) = [
        row
        for row in _measure(model, topo, box, check_carriers=True)
        if row['component_id'] == expected['component_id']
    ]
    if current != expected or list(topo[fid].region_ids) != list(
        topo.dfnd.dfn.region_graph['components'][current['component_id'] - 1][
            'region_ids'
        ]
    ):
        raise ArithmeticError(
            'The local evidence no longer matches the captured spatial support'
        )
    return current


def _reject_alias(topo, fid, model, support, mouth, evidence):
    try:
        _receive_evidence(topo, fid, model, support, mouth, evidence)
    except ValueError as exc:
        if 'different original parent' in str(exc):
            return True
        raise
    raise ArithmeticError('The local evidence bound to a different capture or parent')


def _portable_support(support):
    # Live and restored objects also check the fresh source occurrence UUID.
    return {
        **support,
        'context': {
            key: value
            for key, value in support['context'].items()
            if key != 'source_id'
        },
    }


def _gate_study():
    model = _gates()
    topo = _capture(model)
    graph = topo.dfnd.dfn.region_graph
    left, right = _measure(model, topo, OUTER, check_carriers=True)
    inner = _measure(model, topo, INNER)
    blocked = _measure(model, topo, BLOCKED)
    parents = {c['id']: c['component_key'] for c in graph['components']}
    by_key = {
        f.component_key: f.feature_id
        for f in topo.values()
        if f.feature_type == 'pocket'
    }
    a, b = (by_key[parents[r['component_id']]] for r in (left, right))
    if a == b or not set(left['carrier_ids']) & set(right['carrier_ids']):
        raise ArithmeticError(
            'The box must sample two distinct parents on shared carriers'
        )
    support = _identity(topo, a, model)
    (opening,) = topo.children_of(a)
    mouth = asdict(_reference(topo, opening.feature_id, 'probe_center_opening'))
    (other_opening,) = topo.children_of(b)
    other_mouth = asdict(
        _reference(topo, other_opening.feature_id, 'probe_center_opening')
    )
    evidence = (OUTER, left)
    invalid_parent = _reject_alias(topo, b, model, support, mouth, evidence)
    fresh = _capture(model)
    if (
        _identity(fresh, a, model)['context']['result_key']
        != support['context']['result_key']
    ):
        raise ArithmeticError(
            'Independent capture did not retain the same calculation identity'
        )
    invalid_capture = _reject_alias(fresh, a, model, support, mouth, evidence)

    clone, saved_support, saved_mouth, saved = _restore(
        (topo, support, mouth, evidence)
    )
    clone.rename_feature(a, 'left-side')
    clone.rename_feature(opening.feature_id, 'left-mouth')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        checked = _receive_evidence(
            clone, 'left-side', model, saved_support, saved_mouth, saved
        )
    if checked != left:
        raise ArithmeticError('Saved readback changed the local contact evidence')

    reordered = replace(
        model, atoms=model.atoms[::-1], domain=bounding_box(model)
    ).with_center_hull()
    alternate = _capture(reordered)
    again = _measure(reordered, alternate, OUTER)
    if [r['wall_atom_indices'] for r in again] != [
        r['wall_atom_indices'] for r in (left, right)
    ]:
        raise ArithmeticError('The localized walls changed with source order')
    if list(map(int, alternate.input_context.atom_indices)) != [
        a.source_id for a in reordered.atoms
    ]:
        raise ArithmeticError('The reversed selection lost its ordered source map')
    participants = {'A': [0, 1, 2, 3], 'B': [4, 5]}
    overlapping = {**participants, 'B': [1, 4, 5]}

    def wall_participants(rows, groups):
        return [
            {
                name: sorted(shared)
                for name, ids in groups.items()
                if (shared := set(r['wall_atom_indices']).intersection(ids))
            }
            for r in rows
        ]

    return dict(
        negative_x=left,
        positive_x=right,
        original_support=[
            dict(parent=_portable_support(p), opening=_portable_support(m))
            for p, m in ((support, mouth), (_identity(topo, b, model), other_mouth))
        ],
        inner_walls=[r['wall_atom_indices'] for r in inner],
        blocked_components=len(blocked),
        saved_and_renamed=True,
        wrong_parent_rejected=invalid_parent,
        different_capture_rejected=invalid_capture,
        reversed_source_ids_preserved=True,
        participant_wall_atoms=wall_participants((left, right), participants),
        inner_participant_wall_atoms=wall_participants(inner, participants),
        overlapping_participant_wall_atoms=wall_participants(
            (left, right), overlapping
        ),
        participant_atom_indices=participants,
        overlapping_participant_atom_indices=overlapping,
        dry_bank_count=len(topo.dfnd.dfn.components.dry),
        boxes_nm={
            name: [list(map(str, p)) for p in (box.lower, box.upper)]
            for name, box in (('outer', OUTER), ('inner', INNER), ('blocked', BLOCKED))
        },
        source_sha256=model.source_sha256,
        model_sha256=model.digest,
    )


def _lower_dimensional_study(case):
    is_tip = case == 'tip'
    box = TIP_BOX if is_tip else BELT_BOX
    rows = []
    for delta in (-1, 0, 1):
        if is_tip:
            h = F(5, 2) + F(delta, 2**24)
            model = _small_model(
                [(3, 4, 0), (3, -4, 0), (-5, 0, 0), (0, 0, 12), (0, 0, -h)],
                [2] * 5,
                F(17, 4),
            )
        else:
            model = _small_model(
                [(-3, 0, 0), (0, 0, 0), (3, 0, 0), (0, 16, 0), (0, 0, 16)],
                [F(3, 2), F(1, 2) + F(delta, 8), F(3, 2), F(1, 2), F(1, 2)],
                F(7, 2),
            )
        site = 4 if is_tip else 1
        pieces = _measure(model, _capture(model), box)
        rows.append([r['contacts'][site] for r in pieces if site in r['contacts']])
    dimensions = [max((r['dimension'] for r in row), default=None) for row in rows]
    result = dict(
        dimensions=dimensions,
        witnesses=rows,
        box_nm=[list(map(str, p)) for p in (box.lower, box.upper)],
    )
    if is_tip:
        result['limit_nm'] = rows[1][0]['limit_nm']
    return result


def study_wet() -> dict:
    """Read independently checked small boxes on two parents and tied contacts."""
    return dict(
        schema='topomt.benchlab.bounded-feature-ownership/1',
        gates=_gate_study(),
        tip=_lower_dimensional_study('tip'),
        belt=_lower_dimensional_study('belt'),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study_wet())
