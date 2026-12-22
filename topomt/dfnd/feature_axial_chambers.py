"""Match the two connected parts of a certified axial cut to their cores."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw

from .core.probe_regions import dot, sub
from .feature_section_partition import _feature_section_partition


def _unmeasured_axial_chambers(reason):
    return dict(
        status='unavailable',
        reason=reason,
        section=None,
        portal=None,
        motifs=[],
        shared_region_ids=[],
    )


def _axial_chambers(access, axis, capacity, backend):
    if len(capacity['throats']) != 1:
        return _unmeasured_axial_chambers('requires_one_axial_throat')
    (throat,) = capacity['throats']
    position = tuple(map(F, throat['position_nm']))
    normal = sub(axis[1], axis[0])
    cut = _feature_section_partition(
        access.data,
        access.feature,
        puw.quantity(list(position), 'nm'),
        normal,
        include_volumes=True,
        include_portal_area=True,
        backend=backend,
    )
    out = _unmeasured_axial_chambers('requires_two_parts_joined_by_one_portal')
    out['section'] = dict(
        position_nm=cut['position_nm'],
        normal=cut['normal'],
        status=cut['status'],
        part_count=len(cut['parts']),
        portal_count=len(cut['portals']),
    )
    if (
        cut['status'] != 'separating'
        or len(cut['parts']) != 2
        or len(cut['portals']) != 1
    ):
        return out
    ((portal_id, portal),) = cut['portals'].items()
    part_by_side = {row['side']: (i, row) for i, row in cut['parts'].items()}
    if set(part_by_side) != {'negative', 'positive'}:
        return out
    out['portal'] = dict(
        portal,
        portal_id=portal_id,
        core_ids=list(throat['core_ids']),
        limiting_atom_indices=list(throat['atom_indices']),
    )
    if puw.get_value(portal['area_interval'][0], to_unit='nm**2') <= 0:
        return dict(out, status='unresolved', reason='uncertain_portal_area')

    openings = access.openings
    motifs = []
    for side, sign, core, opening_id in zip(
        ('negative', 'positive'),
        (-1, 1),
        capacity['cores'],
        capacity['opening_ids'],
        strict=True,
    ):
        part_id, row = part_by_side[side]
        witness = tuple(map(F, core['witness_nm']))
        if sign * dot(normal, sub(witness, position)) <= 0 or row['opening_ids'] != [
            opening_id
        ]:
            return dict(
                out, status='unresolved', reason='chamber_core_or_mouth_unassigned'
            )
        volume = row['volume_interval']
        if puw.get_value(volume[0], to_unit='nm**3') <= 0:
            return dict(out, status='unresolved', reason='uncertain_chamber_volume')
        motifs.append(
            dict(
                kind='chamber',
                part_id=part_id,
                core_id=core['core_id'],
                side=side,
                witness_nm=row['witness_nm'],
                core_witness_nm=core['witness_nm'],
                opening_id=opening_id,
                mouth_id=openings[opening_id]['mouth_id'],
                volume_interval=volume,
                regions=row['regions'],
            )
        )
    a, b = motifs
    return dict(
        out,
        status='resolved',
        reason=None,
        motifs=motifs,
        shared_region_ids=sorted(a['regions'].keys() & b['regions'].keys()),
    )
