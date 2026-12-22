"""Infer supported separating planes of a registered wet feature."""

from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations
from math import comb

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from .core.probe_regions import PowerSupport, cross, dot, sub
from .core.section_partition import _plane_polygon, integer_plane
from .core.separator_events import _interval, _surd_key
from .feature_layer_passage import _separator_chord
from .feature_section_access import _SectionAccess
from .feature_wall_events import (
    _read_separator,
    _wall_atoms,
    _wall_track_problem,
    _wall_window,
)
from .wall_areas import _measure


def _positive_wall(row):
    return puw.get_value(row['wall']['interval'][0], to_unit='nm**2') > 0


def _planes(centers, tracks, n):
    planes = defaultdict(set)
    a, b = tracks

    def add(points, m):
        if not any(cross(n, m)):
            return
        m, _ = integer_plane(m, F(0))
        d = dot(m, centers[points[0]])
        if dot(m, a[0]) > d:
            m, d = tuple(-v for v in m), -d
        if max(dot(m, p) for p in a) < d < min(dot(m, p) for p in b):
            planes[m, d].update(points)

    for i, j in combinations(centers, 2):
        # A coplanar floor can support a perpendicular wall through a row.
        add((i, j), cross(sub(centers[j], centers[i]), n))
    for i, j, k in combinations(centers, 3):
        p, q, r = (centers[x] for x in (i, j, k))
        add((i, j, k), cross(sub(q, p), sub(r, p)))
    return planes


def _wall_covers_base(atlas, polygon, plane, owners):
    m, d = plane
    chord = _separator_chord(polygon, (m, d * atlas.scale))
    if chord is None:
        return False
    values = {i: tuple(atlas.power(p, i) for p in chord) for i in owners}
    return not PowerSupport(atlas, chord, values, False).pieces


def _local_wall_regions(areas, regions, atom):
    return [
        rid
        for rid in regions
        if atom in areas[rid]['atoms'] and _positive_wall(areas[rid]['atoms'][atom])
    ]


def _first_chord_contact(atoms, hull, point, direction):
    """Locate the first inflated-ball contact along a free separator chord."""
    side = min(
        (bound - dot(m, point)) / speed
        for m, bound in hull
        if (speed := dot(m, direction)) > 0
    )
    direction2 = dot(direction, direction)
    roots = defaultdict(list)
    for i, center, weight in atoms:
        radial = sub(point, center)
        toward = -dot(radial, direction)
        if toward <= 0:
            continue
        discriminant = toward**2 - direction2 * (dot(radial, radial) - weight)
        if discriminant >= 0:
            key = _surd_key(toward / direction2, -F(1, direction2), discriminant)
            roots[key].append(i)
    ordered = sorted((_interval(key), ids) for key, ids in roots.items())
    if not ordered:
        return []
    (_, high), first = ordered[0]
    if high >= side or (len(ordered) > 1 and high >= ordered[1][0][0]):
        return []
    return sorted(first)


def _supported_joins(sweep, wall, areas, atoms, hull, across):
    joins = []
    bands = sweep['bands']
    directions = across, tuple(-v for v in across)
    for i, event in enumerate(sweep['events']):
        before, after = event['before_band'], event['after_band']
        if (
            event['order'] == 'unresolved'
            or before is None
            or after is None
            or len(bands[before]['anchor_groups']) != 2
        ):
            continue
        contacts = defaultdict(list)
        for j, contact in enumerate(event['contacts']):
            limiting = tuple(contact['atom_indices'])
            if contact['aperture_change'] == 'opens' and set(limiting) <= wall:
                contacts[limiting].append(j)
        if not contacts:
            continue
        matches = defaultdict(list)
        for gap in bands[after]['gaps']:
            if not gap['connects_opposite_anchors']:
                continue
            point = tuple(map(F, gap['witness_nm']))
            bounding = [
                _first_chord_contact(atoms, hull, point, direction)
                for direction in directions
            ]
            if all(len(ids) == 1 for ids in bounding):
                sides = [ids[0] for ids in bounding]
                matches[tuple(sorted(sides))].append((gap, sides))
        for limiting, indices in contacts.items():
            if len(indices) != 1 or len(matches[limiting]) != 1:
                continue
            ((gap, sides),) = matches[limiting]
            walls = {
                a: _local_wall_regions(areas, gap['region_ids'], a) for a in limiting
            }
            if all(walls.values()):
                joins.append(
                    dict(
                        event_index=i,
                        contact_index=indices[0],
                        atom_indices=list(limiting),
                        gap_witness_nm=gap['witness_nm'],
                        gap_region_ids=gap['region_ids'],
                        gap_bounding_atoms=sides,
                        wall_regions_by_atom=walls,
                    )
                )
    return joins


def _motifs(wall):
    motifs = []
    for join in wall['supported_joins']:
        event = wall['events'][join['event_index']]
        contact = event['contacts'][join['contact_index']]
        motifs.append(
            dict(
                deepcopy(join),
                kind='wall_pass',
                height_interval_nm=event['height_interval_nm'].copy(),
                position_interval_nm=deepcopy(contact['position_interval_nm']),
                separator=dict(
                    normal=wall['normal'].copy(), offset_nm=wall['offset_nm']
                ),
            )
        )
    return motifs


@attributed('component_analysis')
def _infer_wall_separators(topo, feature, normal, layers, max_triplets, backend):
    n, _ = integer_plane(normal, F(0))
    lower, upper, tracks = _wall_window(n, layers)
    if len(tracks) != 2:
        raise ValueError('Separator inference requires two basin anchors per layer')
    access = _SectionAccess(topo, feature, backend)
    out = dict(
        **access.context,
        method='wall_separator_inference',
        normal=list(n),
        window_offsets_nm=[str(lower), str(upper)],
        wall_atom_indices=[],
        pair_count=0,
        triplet_count=0,
        max_triplets=max_triplets,
        rejected={},
        candidates=[],
        motifs=[],
    )
    if reason := _wall_track_problem(access, tracks):
        return dict(out, status='unavailable', reason=reason)

    atlas = access.atlas
    planes, facets = access.hull
    base = _plane_polygon(facets, integer_plane(n, lower * atlas.scale))
    base_section = atlas.polygon(base)
    if len({base_section.locate_free(access.scaled(a)) for a, _ in tracks}) == 1:
        return dict(out, status='unresolved', reason='already_connected_at_base')

    areas, _, _ = _measure(access.data, feature)
    atoms = _wall_atoms(access)
    norm2 = dot(n, n)
    centers = {
        i: p
        for i, p, w in atoms
        if i in areas['atoms']
        and _positive_wall(areas['atoms'][i])
        and max(lower - (z := dot(n, p)), F(0), z - upper) ** 2 <= w * norm2
    }
    count = comb(len(centers), 3)
    out.update(
        wall_atom_indices=sorted(centers),
        pair_count=comb(len(centers), 2),
        triplet_count=count,
    )
    if count > max_triplets:
        return dict(out, status='unresolved', reason='triplet_budget_exceeded')

    hull = tuple((v, F(b, atlas.scale)) for v, b in planes)
    local_ids = {source: i for i, (source, _, _) in enumerate(atoms)}
    candidates = []
    rejected: Counter[str] = Counter()
    for plane, support in sorted(_planes(centers, tracks, n).items()):
        if not _wall_covers_base(atlas, base, plane, [local_ids[i] for i in support]):
            rejected['wall_does_not_cover_base'] += 1
            continue
        sweep = _read_separator(access, atoms, n, plane, tracks, lower, upper)
        if not any(
            gap['connects_opposite_anchors']
            for band in sweep['bands']
            for gap in band['gaps']
        ):
            rejected['no_through_gap'] += 1
            continue
        candidates.append(
            dict(
                sweep,
                support_atom_indices=sorted(support),
                supported_joins=_supported_joins(
                    sweep, support, areas['regions'], atoms, hull, cross(n, plane[0])
                ),
            )
        )
    status = (
        'resolved'
        if len(candidates) == 1
        else 'ambiguous'
        if candidates
        else 'unresolved'
    )
    return dict(
        out,
        status=status,
        reason=None if candidates else 'no_supported_separator',
        rejected=dict(rejected),
        candidates=candidates,
        motifs=_motifs(candidates[0]) if status == 'resolved' else [],
    )
