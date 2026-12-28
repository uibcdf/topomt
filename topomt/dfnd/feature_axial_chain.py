"""Resolve a serial partition at the captured probe without registering children."""

from fractions import Fraction as F
from itertools import pairwise

from topomt import pyunitwizard as puw

from .core.probe_regions import dot, sub
from .feature_joint_partition import _feature_joint_partition


def _empty_chain(reason, *, status='unavailable'):
    return dict(status=status, reason=reason, partition_key=None, rooms=[], portals=[])


def _chain_parts(cut, cores, plane_ids):
    """Match a peak to the unique connected part in its open slab."""
    by_sector = {tuple(row['sector']): pid for pid, row in cut['parts'].items()}
    if len(by_sector) != len(cores):
        return None
    ordered = []
    for i, core in enumerate(cores):
        witness = tuple(map(F, core['witness_nm']))
        signs = [0] * len(plane_ids)
        for j, plane_id in enumerate(plane_ids):
            plane = cut['planes'][plane_id]
            signs[plane_id] = 1 if j < i else -1
            height = dot(plane['normal'], witness) - F(plane['offset_nm'])
            if signs[plane_id] * height <= 0:
                return None
        part_id = by_sector.get(tuple(signs))
        if part_id is None:
            return None
        ordered.append(part_id)
    return ordered


def _match_chain(cut, capacity, openings):
    """Return a complete oriented path or leave every part on the parent."""
    throats, cores = capacity['throats'], capacity['cores']
    n = len(throats)
    if (
        cut['status'] != 'separating'
        or len(cores) != n + 1
        or len(cut['planes']) != n
        or len(cut['parts']) != len(cores)
        or len(cut['portals']) != n
        or len(cut['blocked_portals']) != n
        or len(cut['remaining_components']) != len(cores)
    ):
        return _empty_chain('requires_one_connected_room_per_core')

    # Integer plane normalization can change sort order. Match the exact
    # stations, preserving axial order even at simultaneous capacity joins.
    by_station = {
        tuple(plane['stations_nm'][0]): i
        for i, plane in enumerate(cut['planes'])
        if len(plane['stations_nm']) == 1
    }
    by_plane = {
        row['plane_id']: row for row in cut['portals'].values() if row['blocked']
    }
    stations = [tuple(t['position_nm']) for t in throats]
    if (
        len(by_station) != n
        or set(by_station) != set(stations)
        or set(by_plane) != set(range(n))
    ):
        return _empty_chain('requires_one_portal_per_throat')
    planes = [by_station[p] for p in stations]
    order = _chain_parts(cut, cores, planes)
    if order is None:
        return _empty_chain('unassigned_axial_core', status='unresolved')

    rooms = []
    start, end = capacity['opening_ids']
    for i, pid in enumerate(order):
        part = cut['parts'][pid]
        expected = [start] if i == 0 else [end] if i == n else []
        if part['opening_ids'] != expected:
            return _empty_chain('requires_exterior_openings_at_chain_ends')
        if puw.get_value(part['volume_interval'][0], to_unit='nm**3') <= 0:
            return _empty_chain('uncertain_chamber_volume', status='unresolved')
        rooms.append(
            dict(
                part_id=pid,
                core_id=cores[i]['core_id'],
                witness_nm=part['witness_nm'],
                opening_ids=expected,
                mouth_ids=[openings[oid]['mouth_id'] for oid in expected],
                portal_sides={},
                volume_interval=part['volume_interval'],
                regions=part['regions'],
            )
        )

    portals = []
    for j, (a, b) in enumerate(pairwise(rooms)):
        portal = by_plane[planes[j]]
        part_ids = [a['part_id'], b['part_id']]
        core_ids = [a['core_id'], b['core_id']]
        if portal['part_ids'] != part_ids or throats[j]['core_ids'] != core_ids:
            return _empty_chain('requires_consecutive_portals')
        if puw.get_value(portal['area_interval'][0], to_unit='nm**2') <= 0:
            return _empty_chain('uncertain_portal_area', status='unresolved')
        a['portal_sides'][j] = 'negative'
        b['portal_sides'][j] = 'positive'
        portals.append(
            dict(
                throat_index=j,
                position_nm=list(stations[j]),
                normal=cut['planes'][planes[j]]['normal'],
                part_ids=portal['part_ids'],
                witness_nm=portal['witness_nm'],
                area_interval=portal['area_interval'],
            )
        )
    return dict(
        status='resolved',
        reason=None,
        partition_key=cut['partition_key'],
        rooms=rooms,
        portals=portals,
    )


def _axial_chain(access, axis, capacity, backend):
    normal = sub(axis[1], axis[0])
    sections = [
        (puw.quantity(list(map(F, t['position_nm'])), 'nm'), normal)
        for t in capacity['throats']
    ]
    cut = _feature_joint_partition(
        access.data,
        access.feature,
        sections,
        include_volumes=True,
        include_portal_areas=True,
        backend=backend,
    )
    return _match_chain(cut, capacity, access.openings)
