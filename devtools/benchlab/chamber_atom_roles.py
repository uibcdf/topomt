"""Compare each registered chamber with a separate all-atom box calculation."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from pathlib import Path
from typing import Literal

from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.exposed_walls import _area, _face_terms
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.limiting_contacts import _local_contacts
from devtools.benchlab.probe_access_volumes import _check_model, _sum
from devtools.benchlab.shore_bounds import _checked_local
from devtools.benchlab.tube_core_fields import fixture
from devtools.reference_validator.model import Box, Model, decode_point, record_digest
from devtools.reference_validator.verify._interval import _exact, _Interval
from devtools.reference_validator.verify.edge_volume import (
    assigned_faces,
    triangle_flux,
)
from topomt import pyunitwizard as puw


def _reference(model, box):
    # Build the box from the ring coordinates alone, before reading DFND.
    local, proof, checked, cells = _checked_local(model, box)
    (region,) = checked['regions']
    rid = region['region_id']
    labels = {decode_point(checked['nodes'][i]): rid for i in region['node_ids']}
    contacts = _local_contacts((local, cells, labels), rid)
    sites = {a.center: a.source_id for a in local.atoms}
    walls: dict[int, _Interval] = {}
    for center, radius, tri, owner in assigned_faces(local, cells, checked):
        if owner != rid:
            raise ArithmeticError('A reference face belongs to another region')
        volume = triangle_flux(center, radius, tri, 256)
        terms = _face_terms(center, radius, tri, volume, set())
        if terms is not None:
            i = sites[center]
            walls[i] = walls.get(i, _exact(0)) + terms[1]
    return record_digest(proof), contacts, {i: _area(v) for i, v in walls.items()}


def _compare(record, expected):
    lo, hi = (float(puw.get_value(v, to_unit='nm**2')) for v in record['interval'])
    if (
        record['status'] == 'unresolved'
        or expected.upper - expected.lower > F(1, 10**12)
        or F(hi) - F(lo) > F(1, 10**12)
        or max(F(lo), expected.lower) > min(F(hi), expected.upper)
    ):
        raise ArithmeticError('The independent area and public bounds disagree')
    return [lo, hi]


def _chamber(model, reference, report, sign, cut):
    digest, contacts, walls = reference
    link = report['part_of']
    if (
        F(link.position_nm[0]) != cut
        or any(map(F, link.normal[1:]))
        or sign * (F(link.core_witness_nm[0]) - cut) <= 0
    ):
        raise ArithmeticError('The registered cut differs from the ring plane')
    atoms = {}
    contact_areas = []
    for atom in model.atoms:
        i = atom.source_id
        kind = contacts.get(i, {}).get('kind', 'excluded')
        wall = walls.get(i, _exact(0))
        if report['atoms'][i]['kind'] != kind or (kind == 'patch') != (wall.lower > 0):
            raise ArithmeticError('Contact rank disagrees with the reference')
        contact = wall * _exact((atom.radius / (atom.radius + model.probe)) ** 2)
        contact_areas.append(contact)
        atoms[i] = dict(
            kind=kind,
            wall_nm2=_compare(report['atoms'][i]['wall'], wall),
            contact_nm2=_compare(report['atoms'][i]['contact'], contact),
            reference_wall_nm2=[str(wall.lower), str(wall.upper)],
        )
    return dict(
        feature_id=link.child_id,
        parent_id=link.parent_id,
        mouth_id=link.mouth_id,
        support_key=link.child_support.key,
        region_ids=sorted(report['regions']),
        support_atom_indices=report['support_atom_indices'],
        wall_atom_indices=report['wall_atom_indices'],
        contactable_atom_indices=report['contactable_atom_indices'],
        wall_nm2=_compare(report['wall'], _sum(walls.values())),
        contact_nm2=_compare(report['contact'], _sum(contact_areas)),
        reference_certificate_sha256=digest,
        atoms=atoms,
    )


def _tube_model(case: Literal['original', 'buried', 'offset']) -> tuple[Model, F]:
    if case not in ('original', 'buried', 'offset'):
        raise ValueError('Unknown chamber atom control')
    model = fixture(0.215, 'buried' if case == 'buried' else 'original')
    cut = F(1, 32) if case == 'offset' else F(0)
    if cut:
        model = replace(
            model,
            atoms=tuple(
                replace(a, center=(cut, *a.center[1:])) if a.center[0] == 0 else a
                for a in model.atoms
            ),
            source_sha256=record_digest([model.source_sha256, 'middle_x_nm', str(cut)]),
        )
    return model, cut


def study(case: Literal['original', 'buried', 'offset']) -> dict:
    """Check both chambers at 0.215 nm on one frozen tube or its offset control."""
    model, cut = _tube_model(case)
    if not isinstance(model.domain, Box):
        raise ValueError('The chamber reference requires the rectangular tube hull')
    lo, hi = model.domain.lower, model.domain.upper
    references = [
        _reference(model, Box(lo, (cut, *hi[1:]))),
        _reference(model, Box((cut, *lo[1:]), hi)),
    ]
    topo = _capture(model)
    _check_model(topo.dfnd, model)
    (channel,) = [fid for fid in topo if topo[fid].feature_type == 'channel']
    ids = topo.register_axial_chambers(channel, backend='python')
    chambers = [
        _chamber(model, ref, topo.get_feature_atom_contacts(fid), sign, cut)
        for ref, fid, sign in zip(references, ids, (-1, 1), strict=True)
    ]
    return dict(
        case=case,
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        cut_x_nm=str(cut),
        result_key=topo.dfnd.dfn.parameters['result_key'],
        chambers=chambers,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.chamber-atom-roles/1',
            cases=[study(case) for case in ('original', 'buried', 'offset')],
        ),
    )
