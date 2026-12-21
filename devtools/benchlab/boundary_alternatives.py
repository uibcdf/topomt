"""Compare several boundary choices on a shared exact spatial arrangement."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from time import perf_counter

from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.joint_partition_reference import verify_joint
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.section_partition_study import _checker
from devtools.reference_validator.power_cells import topology_certificate
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.core.probe_regions import dot
from topomt.dfnd.core.section_partition import SectionAtlas, integer_plane, opposite
from topomt.dfnd.feature_depth import _parent
from topomt.dfnd.feature_joint_partition import (
    _arrangement_parts,
    _portals,
    _remaining,
    _selected_planes,
)
from topomt.dfnd.feature_section_partition import _original_locator, _with_volumes


def _choices(topo, sections, component_id):
    """Record a rejected station without applying a partial candidate."""
    choices, rejected = {}, {}
    for name, stations in sections.items():
        if not stations:
            raise ValueError(f'Boundary candidate {name!r} has no sections')
        missing = []
        for i, (p, _) in enumerate(stations):
            row = locate_anchor(topo.dfnd, puw.quantity(list(p), 'nm'))
            if row['hull'] != 'interior' or row['component_id'] != component_id:
                missing.append(i)
        if missing:
            rejected[name] = dict(status='unavailable', unavailable_sections=missing)
        else:
            choices[name] = stations
    return choices, rejected


def _anchor_locations(data, anchors):
    original = {}
    for name, p in anchors.items():
        row = locate_anchor(data, puw.quantity(list(p), 'nm'))
        original[name] = dict(
            hull=row['hull'],
            fit=row['fit'],
            component_id=row['component_id'],
            access=row['access'],
            opening_ids=None
            if row['openings'] is None
            else [o['id'] for o in row['openings']],
        )
    return original


def _anchor_parts(component, atlas, planes, sectors, offsets, anchors, original):
    incident = {}
    for name, p in anchors.items():
        if original[name]['component_id'] != component['id']:
            incident[name] = set()
            continue
        scaled = tuple(x * atlas.scale for x in p)
        heights = [dot(n, scaled) - offset for n, offset in planes]
        incident[name] = {
            side.locate(scaled) + offsets[signs]
            for signs, (_, side) in sectors.items()
            if all(s * h >= 0 for s, h in zip(signs, heights, strict=True))
        }
        if not incident[name]:
            raise ArithmeticError('A free anchor has no incident part')
    return incident


def _patch_sets(geometry, planes, supports, choices):
    atlas = geometry.atlas
    plane_ids = {plane: i for i, plane in enumerate(planes)}
    selected = {}
    for name, stations in choices.items():
        rows = defaultdict(set)
        for p, normal in stations:
            q = tuple(x * atlas.scale for x in p)
            plane = integer_plane(normal, dot(normal, q))
            if next(v for v in plane[0] if v) < 0:
                plane = opposite(plane)
            i = plane_ids[plane]
            rows[i].add(supports[i].locate_free(q))
        selected[name] = rows
    return selected


def _comparison(a, b, volumes):
    if a == b:
        relation = 'equal'
    elif a < b:
        relation = 'proper_subset'
    elif a > b:
        relation = 'proper_superset'
    else:
        relation = 'overlap' if a & b else 'disjoint'
    result = dict(support=relation)
    if volumes:
        result['volume'] = {
            key: tube._save(_sum(volumes[i] for i in ids))
            for key, ids in (
                ('intersection', a & b),
                ('only_left', a - b),
                ('only_right', b - a),
                ('symmetric_difference', a ^ b),
            )
        }
    return result


def compare(
    topo,
    feature,
    model,
    sections,
    anchors,
    *,
    measure,
    certificate=None,
    check_reference=True,
):
    """Compare anchored connected pieces at one probe, with optional volume bounds.

    Each candidate maps to a sequence of (rational point in nm, normal)
    pairs. All candidates use the same captured parent. Anchor names
    label observers and never influence the selected section patches.
    This BenchLab record uses one arrangement for every available
    candidate. Volume fields are explicitly in nm cubed.
    """
    data = topo.dfnd
    graph, component = _parent(data, feature)
    choices, candidates = _choices(topo, sections, component['id'])
    original = _anchor_locations(data, anchors)
    result = dict(
        model_sha256=model.digest,
        feature_id=feature.feature_id,
        component_key=component['component_key'],
        result_key=data.dfn.parameters['result_key'],
        opening_ids=component['opening_ids'],
        probe=dict(value=str(model.probe), unit='nm'),
        volume_unit='nm**3',
        anchors_nm={name: list(map(str, p)) for name, p in anchors.items()},
        anchor_original=original,
        sections={
            name: [
                dict(position_nm=list(map(str, p)), normal=list(map(str, n)))
                for p, n in ss
            ]
            for name, ss in sections.items()
        },
        candidates=candidates,
        comparisons={},
        reference=None,
    )
    stations = [station for selection in choices.values() for station in selection]
    if not stations:
        return result

    start = perf_counter()
    geometry = SectionAtlas(data.network, data.dfn.query.probe_radius)
    atlas = geometry.atlas
    planes, supports, blocked, plane_records = _selected_planes(geometry, stations)
    sectors = geometry.arrangement(planes)
    locate = _original_locator(data, graph, atlas)
    parts, owners, offsets, clipped = _arrangement_parts(
        geometry, sectors, planes, locate, component
    )
    portals = _portals(
        geometry, sectors, offsets, owners, parts, planes, supports, blocked
    )
    overlay = dict(planes=plane_records, parts=parts, portals=portals)
    incident = _anchor_parts(
        component, atlas, planes, sectors, offsets, anchors, original
    )
    all_patches = _patch_sets(geometry, planes, supports, choices)
    portal_patches = {
        i: supports[row['plane_id']].locate_free(
            tuple(F(x) * atlas.scale for x in row['witness_nm'])
        )
        for i, row in portals.items()
    }
    print(f'shared topology {perf_counter() - start:.3f} s', flush=True)
    start = perf_counter()
    shared = (
        _with_volumes(geometry, data, graph, component, parts, clipped)
        if measure
        else {}
    )
    volumes = {
        i: _sum(tube._interval(v) for v in bounds.values())
        for i, bounds in shared.items()
    }
    if measure:
        print(f'fractional volumes {perf_counter() - start:.3f} s', flush=True)
    anchored = defaultdict(dict)
    for name, patches in all_patches.items():
        blocked_ids = [
            i
            for i, row in portals.items()
            if portal_patches[i] in patches.get(row['plane_id'], ())
        ]
        selected = {
            i: row | dict(blocked=i in blocked_ids) for i, row in portals.items()
        }
        remaining = _remaining(parts, selected, {})
        groups = [{*row['part_ids']} for row in remaining]
        anchor_components = {}
        for label, cells in incident.items():
            xyz = tuple(x * atlas.scale for x in anchors[label])
            on_barrier = (
                any(
                    dot(planes[i][0], xyz) == planes[i][1]
                    and supports[i].locate_free(xyz) in chosen
                    for i, chosen in patches.items()
                )
                if cells
                else False
            )
            zone = [i for i, ids in enumerate(groups) if ids & cells]
            if not on_barrier and len(zone) > 1:
                raise ArithmeticError('A free unblocked anchor has ambiguous ownership')
            anchor_components[label] = zone[0] if zone and not on_barrier else None
            if anchor_components[label] is not None:
                anchored[label][name] = groups[zone[0]]
        pieces = [
            {k: row[k] for k in ('opening_ids', 'part_ids', 'boundary_portal_ids')}
            | (
                dict(volume=tube._save(_sum(volumes[i] for i in row['part_ids'])))
                if volumes
                else {}
            )
            for row in remaining
        ]
        candidates[name] = dict(
            status='bypass' if len(groups) == 1 else 'separating',
            blocked_portals=blocked_ids,
            pieces=pieces,
            anchors=anchor_components,
        )
    if check_reference:
        start = perf_counter()
        proof = certificate if certificate is not None else topology_certificate(model)
        solver, openings = _checker(model, data, proof)
        result['reference'] = verify_joint(
            solver,
            proof,
            overlay | dict(remaining_components=_remaining(parts, portals, {})),
            openings,
            alternatives={name: (choices[name], candidates[name]) for name in choices},
        )
        print(f'independent reference {perf_counter() - start:.3f} s', flush=True)
    result['comparisons'] = {
        label: [
            dict(left=a, right=b, **_comparison(rows[a], rows[b], volumes))
            for a, b in combinations(sorted(rows), 2)
        ]
        for label, rows in anchored.items()
    }
    return result | dict(
        overlay=overlay
        | dict(
            parts={
                i: {k: row[k] for k in ('sector', 'witness_nm', 'opening_ids')}
                | (
                    dict(
                        region_volumes={
                            rid: tube._save(tube._interval(bounds))
                            for rid, bounds in shared[i].items()
                        }
                    )
                    if volumes
                    else {}
                )
                for i, row in parts.items()
            }
        ),
        part_volumes={i: tube._save(v) for i, v in volumes.items()},
    )
