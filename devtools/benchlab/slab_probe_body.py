"""Certify body placements and atomic contacts from captured route windows."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_study import _receive
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import _snapshot
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.route_window_policy import _coordinates
from devtools.benchlab.slab_boundary_study import _single_parent
from devtools.reference_validator.model import _determinant, point
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from devtools.reference_validator.verify.polytope import _cross
from topomt.dfnd.core.beach import _cell_test, _combine, _mean, _shore_normal
from topomt.dfnd.core.mesh_seams import _check_single_cover
from topomt.dfnd.core.probe_regions import along, dot, height, sub
from topomt.dfnd.core.region_contacts import _partition_contacts
from topomt.dfnd.core.region_walls import _partition_walls
from topomt.dfnd.core.shore_reach import _box, _separation2
from topomt.dfnd.feature_section_access import (
    _pieces,
    _record_piece,
    _SectionAccess,
    _slab,
)
from topomt.dfnd.slab_boundary import (
    _selected_parts,
    _shore_records,
    _wet_carrier_witness,
)

PROTOCOL = local.ROOT / 'devguide/DFND/slab_probe_body_protocol.md'
PROTOCOL_SHA = '69d5687c8e6abd0cbdbc0fa7568daab5584f500650c9be6f514e37ae97f68358'
WALL = local.ARTIFACTS / 'slab_boundary_v1.json.gz'
WALL_SHA = '8806c8e422d4a4a5ebb3f3aa3cf71c1c1532f8fc82791ccc0389abea584bbbb9'
MAX_CUTS = 4


def _six_volume(vertices):
    a, *rest = vertices
    return abs(_determinant(*(sub(b, a) for b in rest)))


def _dry_certificate(vertices, center, interior, radius):
    """Certify a positive subset of one dry tetrahedron within one probe ball."""
    full = _six_volume(vertices)
    pieces = [
        _six_volume(vertices[:i] + (interior,) + vertices[i + 1 :]) for i in range(4)
    ]
    d2 = _squared(center, interior)
    if not all(pieces) or sum(pieces) != full or d2 >= radius**2:
        raise ArithmeticError('Expected a strict dry placement inside the probe')
    worst = max(_squared(center, v) for v in vertices)
    limit = F(1, 2)
    if worst > d2:
        limit = min(limit, (radius**2 - d2) / (2 * (worst - d2)))
    # A dyadic contraction keeps the determinant bound compact even
    # when the exact center and dry point have large rational coordinates.
    bits = limit.denominator.bit_length() - limit.numerator.bit_length()
    fraction = F(1, 1 << bits)
    if fraction > limit:
        fraction /= 2
    tetra = tuple(along(interior, v, fraction) for v in vertices)
    if any(_squared(center, v) >= radius**2 for v in tetra):
        raise ArithmeticError('The dry volume witness exceeds the probe radius')
    return tetra, fraction**3 * full / 6


def _strict_shore_point(polygon, q):
    normal = _cross(sub(polygon[1], polygon[0]), sub(polygon[2], polygon[0]))
    turns = [
        dot(normal, _cross(sub(b, a), sub(q, a)))
        for a, b in zip(polygon, polygon[1:] + polygon[:1], strict=True)
    ]
    return dot(normal, sub(q, polygon[0])) == 0 and (min(turns) > 0 or max(turns) < 0)


def _support(access, side, carriers, selected, caps):
    ids = {}
    network, atlas = access.data.network, access.atlas
    for tid in access.parent['tetrahedron_ids']:
        coords = [atlas.xyz[i] for i in network.tetra_atoms[tid]]
        if any(all(height(cap, p) >= 0 for p in coords) for cap in caps):
            continue
        p = _wet_carrier_witness(network, atlas, side, carriers, tid, selected)
        if p is not None:
            ids[tid] = atlas.witnesses_nm(p)
    atoms = {
        int(network.atom_indices_map[i]) for t in ids for i in network.tetra_atoms[t]
    }
    return dict(tetrahedra=ids, atom_indices=sorted(atoms))


def _contacts(access, model, parts, selected, caps):
    atlas, source = access.atlas, access.data.network.atom_indices_map
    walls = _partition_walls(atlas, parts, (selected,))
    contacts = _partition_contacts(atlas, parts, walls, {selected}, atlas.sites)[
        selected
    ]

    def power(x, i):
        atom = model.atoms[i]
        return _squared(x, atom.center) - (atom.radius + model.probe) ** 2

    rows = {}
    for i, (dim, site, v, a, b) in contacts.items():
        raw = (v, a) if b is None else (v, a, b)
        approach, start, *ends = [point([F(x, atlas.scale) for x in p]) for p in raw]
        if any(height(cap, p) > 0 for p in raw for cap in caps) or not point_is_free(
            model, approach
        ):
            raise ArithmeticError(
                'A limiting contact leaves the checked center support'
            )
        for sample in (start, *ends):
            if power(sample, i) != power(sample, site) or power(sample, i) != min(
                power(sample, j) for j in range(len(model.atoms))
            ):
                raise ArithmeticError(
                    'The contact chord disagrees with independent atom powers'
                )
        if (
            power(start, i) != 0
            if b is None
            else not power(start, i) > 0 > power(ends[0], i)
        ):
            raise ArithmeticError('The contact witness has an invalid exact sign')
        rows[int(source[i])] = dict(
            dimension=dim,
            approach_atom_index=int(source[site]),
            approach_nm=atlas.witnesses_nm(v),
            limit_nm=atlas.witnesses_nm(a) if b is None else None,
            chord_nm=_coordinates([start, *ends]) if ends else None,
        )
    return dict(
        lining_atom_indices=sorted(int(source[i]) for i in walls[selected]), atoms=rows
    )


def _reach(atlas, sources, selected, polygon, normal, dry_vertices, radius):
    polygon_box = _box(polygon)
    polygon_center, dry_center = _mean(polygon), _mean(dry_vertices)
    rows = []
    for part, bounds in sources:
        if _separation2(bounds, polygon_box) >= radius**2:
            rows.append(dict(status='excluded', method='box_separation'))
            continue
        vertices = part[1]
        means = (_mean(vertices), polygon_center, dry_center)
        row = _cell_test(
            atlas, part, selected, polygon, normal, means, radius, MAX_CUTS, vertices
        )
        if row['status'] == 'reached':
            return row
        rows.append(row)
    return _combine(rows)


def _reach_targets(
    access, model, side, parts, selected, caps, structural, axis, bounds
):
    atlas, network = access.atlas, access.data.network
    radius = model.probe * atlas.scale
    sources = [(part, _box(part[1])) for part in parts]
    certificates, targets = {}, {}
    i_atoms = [a.center for a in model.atoms]
    for pid, (wet, dry, bank, polygon_nm) in sorted(access.shores[0].items()):
        polygon = tuple(point(list(map(F, q))) for q in polygon_nm)
        scaled_polygon = tuple(access.scaled(q) for q in polygon)
        wet_ids, dry_ids = [
            tuple(sorted(map(int, network.tetra_atoms[t]))) for t in (wet, dry)
        ]
        vertices = tuple(i_atoms[i] for i in dry_ids)
        dry_scaled = tuple(atlas.xyz[i] for i in dry_ids)
        normal = _shore_normal(atlas, wet_ids, dry_ids, scaled_polygon)
        row = _reach(
            atlas, sources, selected, scaled_polygon, normal, dry_scaled, radius
        )
        if row['status'] == 'reached':
            center, beach, past = [
                point(list(map(F, row[f'{name}_nm'])))
                for name in ('center', 'beach', 'past_beach')
            ]
            scaled = access.scaled(center)
            if (
                not point_is_free(model, center)
                or any(height(cap, scaled) > 0 for cap in caps)
                or side.locate(scaled) != selected
                or not _strict_shore_point(polygon, beach)
                or _squared(center, beach) >= model.probe**2
            ):
                raise ArithmeticError(
                    'A shore placement disagrees with the independent geometry'
                )
            tetra, volume_lower = _dry_certificate(vertices, center, past, model.probe)
            if (
                dry not in certificates
                or F(certificates[dry]['lower_nm3']) < volume_lower
            ):
                certificates[dry] = dict(
                    shore_id=pid,
                    subset_nm=_coordinates(tetra),
                    lower_nm3=str(volume_lower),
                )
            row['past_beach_beyond_caps'] = any(
                height(cap, access.scaled(past)) > 0 for cap in caps
            )
            lower, upper = bounds
            row['past_beach_cap_overshoot_nm'] = str(
                max(F(0), lower - past[axis], past[axis] - upper)
            )
            row['shore_beyond_caps'] = any(
                height(cap, access.scaled(beach)) > 0 for cap in caps
            )
        targets[pid] = dict(
            row,
            incident_in_slab=pid in structural,
            dry_tetrahedron_id=dry,
            dry_bank_id=bank,
        )
    lower = sum(F(r['lower_nm3']) for r in certificates.values())
    return dict(
        shores=targets, dry_certificates=certificates, past_beach_lower_nm3=str(lower)
    )


def _selected_slab(topo, station, axis, lower, upper, backend):
    access = _SectionAccess(topo, _single_parent(topo), backend)
    normal = tuple(F(i == axis) for i in range(3))
    limits = [
        tuple(x if i == axis else q for i, q in enumerate(station))
        for x in (lower, upper)
    ]
    description, caps = _slab(normal, station, limits, access.atlas)
    groups, selected, (side, cells) = _pieces(
        access.atlas, access.hull[1], access.scaled(station), normal, caps, True
    )
    piece = _record_piece(
        groups[selected],
        access.locate,
        access.hull[0],
        caps,
        access.parent['id'],
        access.patch_opening,
        access.openings,
    )
    return access, description, caps, piece, (side, cells, selected)


def _observe(topo, model, station, axis, lower, upper, backend, expected):
    before = _snapshot(topo)
    access, description, caps, piece, (side, cells, selected) = _selected_slab(
        topo, station, axis, lower, upper, backend
    )
    parts = list(_selected_parts(side, cells, selected))
    carriers = {part[0]: cells[part[0]] for part in parts}
    structural, _ = _shore_records(
        access.data.network,
        access.shores[0],
        access.atlas,
        side,
        carriers,
        caps,
        selected,
    )
    atoms = _contacts(access, model, parts, selected, caps)
    checks = {
        'model': (model.digest, expected['model_sha256']),
        'openings': (sorted(piece['openings']), expected['opening_ids']),
        'unresolved hull points': (piece['unresolved_hull_points'], 0),
        'wall atoms': (
            atoms['lining_atom_indices'],
            sorted(map(int, expected['atoms'])),
        ),
        'structural shores': (sorted(structural), sorted(map(int, expected['shores']))),
    }
    for name, (actual, frozen) in checks.items():
        if actual != frozen:
            raise ArithmeticError(
                f'Slab {name} differ from the wall study: {actual} vs {frozen}'
            )
    rows = access.data.network.tetra_atoms
    _check_single_cover(
        access.atlas,
        (
            tuple(sorted(map(int, rows[cell['tetrahedron_id']])))
            for cell in access.graph['cells']
            if cell['rule'] != 'flat'
        ),
    )
    support = _support(access, side, carriers, selected, caps)
    reach = _reach_targets(
        access, model, side, parts, selected, caps, structural, axis, (lower, upper)
    )
    if (
        not reach['dry_certificates']
        or _snapshot(topo) != before
        or before != expected['state']
    ):
        raise ArithmeticError('Probe placements or original support identities changed')
    return dict(
        feature_id=access.feature.feature_id,
        state=before,
        model_sha256=model.digest,
        station_nm=list(map(str, station)),
        probe_nm=str(model.probe),
        slab=description,
        status=expected['status'],
        opening_ids=expected['opening_ids'],
        support=support,
        structural_shore_ids=sorted(structural),
        **atoms,
        **reach,
    )


def _case_sources(backend):
    original = local.model_for(local.TUBE, 1.4)
    topo, _, model = _receive(local.TUBE, 1.4, backend, original)
    model = model.with_center_hull()
    station = local.station_positions(local.TUBE, local.tube_path(model))[3]
    yield local.TUBE, topo, model, station, 2, F(-3, 20), F(3, 20)
    model, _, _ = inputs('four_arm_crossing')
    model = model.with_center_hull()
    topo, _, _, _ = _capture(model, backend)
    yield 'crossing_wide', topo, model, (F(1, 25), F(0), F(0)), 0, F(3, 100), F(1, 20)


def replay(backend: Literal['python', 'rust']) -> dict:
    """Retest the two previously checked windows with exact body witnesses."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    expected = json.loads(gzip.decompress(local._checked_bytes(WALL, WALL_SHA)))[
        'cases'
    ]
    results = {}
    start = perf_counter()
    for name, topo, model, station, axis, lower, upper in _case_sources(backend):
        results[name] = _observe(
            topo, model, station, axis, lower, upper, backend, expected[name]
        )
        print(name, f'{perf_counter() - start:.2f}s', flush=True)
        start = perf_counter()
    return dict(
        schema='topomt.benchlab.slab-probe-body/1',
        protocol_sha256=PROTOCOL_SHA,
        wall_sha256=WALL_SHA,
        max_cuts=MAX_CUTS,
        cases=results,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh output path')
    _write(args.output, replay(args.backend))
