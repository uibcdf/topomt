"""Verify a selected slab piece's wall and structural contacts independently."""

import argparse
import gzip
import json
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter
from typing import Literal

from devtools.benchlab import local_exit_reference as local
from devtools.benchlab.connected_section_access import _quantity
from devtools.benchlab.exposed_walls import _plane
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.junction_reference import _clip as _clip_polygon
from devtools.benchlab.limiting_contacts import _section
from devtools.benchlab.local_exit_study import _receive
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.probe_access_volumes import _clip, _faces_and_volume
from devtools.benchlab.public_section_exits import _snapshot
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import CASE as LATTICE
from devtools.benchlab.simple_cubic_lattice import model_at
from devtools.benchlab.wall_sections import _interval, _piece, _prepare
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from devtools.reference_validator.verify.polytope import _cross, _vertices
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result

PROTOCOL = local.ROOT / 'devguide/DFND/slab_boundary_protocol.md'
PROTOCOL_SHA = '546e5f4698de2a7a2256fac0f5d66f0f3a3b36a18655ba9184bf344e9c5a64c8'
LANES_SHA = '199c34fed82d405d949f1f4e2a28da80d50a65715057b257eba4d9b263a1f2f3'


def _cuts(axis, lo, hi):
    return tuple(
        (
            *tuple(sign * offset.denominator if i == axis else 0 for i in range(3)),
            offset.numerator,
        )
        for sign, offset in ((-1, -lo), (1, hi))
    )


def _on_plane(p, plane):
    return sum(x * v for x, v in zip(p, plane[:3], strict=True)) == plane[3]


def _scaled_planes(planes, scale):
    for plane in planes:
        offset = plane[3] * scale
        yield tuple(v * offset.denominator for v in plane[:3]), offset.numerator


def _band_atoms(model, prepared, window, exclude_arms):
    """Check supplied atomic sections using the verified whole-hull cells."""
    scale, original, cells = prepared
    hull = {_plane(p[:3], p[3]) for p in domain_planes(model)}
    limits = _cuts(*window)
    arm_cuts = _cuts(1, F(-1, 4), F(1, 4)) if exclude_arms else ()
    areas = {}
    for atom in model.atoms:
        site = atom.source_id
        clip = _clip(original[site], list(_scaled_planes(limits, scale)))
        faces, size = _faces_and_volume(clip, scale)
        if not size or not cells[site]['free_vertices']:
            continue
        r2 = (atom.radius + model.probe) ** 2
        if arm_cuts:
            clip = _clip(clip, list(_scaled_planes(arm_cuts, scale)))
            faces, size = _faces_and_volume(clip, scale)
            if not size:
                continue
            if any(
                _on_plane(p, cap) and _squared(p, atom.center) > r2
                for face in faces
                for p in face
                for cap in arm_cuts
            ):
                raise ArithmeticError('The independently clipped arm separator is open')
        support = tuple(
            sorted(set(cells[site]['support_planes']).union(limits, arm_cuts))
        )
        verts = _vertices(support, HullLimits())
        clipped = {p for face in faces for p in face}
        if set(verts) != clipped:
            raise ArithmeticError(
                f'Clipped area support differs from independent vertices for atom {site}'
            )
        if _section(verts, support, atom.center, r2)['kind'] != 'patch':
            continue
        _, wall, _, _ = _piece(atom, model.probe, faces, hull, window[0], window[2])
        if wall.lower <= 0:
            raise ArithmeticError(
                'The independent wall patch has no positive lower area'
            )
        areas[site] = wall
    return areas


def _bounds(measurement):
    return [
        str(F(puw.get_value(value, to_unit='nm**2')))
        for value in measurement['interval']
    ]


def _area2(polygon):
    vectors = [
        tuple(x - y for x, y in zip(p, polygon[0], strict=True)) for p in polygon[1:]
    ]
    normal = tuple(map(sum, zip(*(_cross(a, b) for a, b in zip(vectors, vectors[1:])))))
    return F(sum(x * x for x in normal), 4)


def _verify_shores(topo, parent, model, limits, shores):
    original = topo.get_feature_face_contacts(parent.feature_id)
    atoms = {a.source_id: a.center for a in model.atoms}
    banks = {b.component_id: set(b.node_indices) for b in topo.dfnd.dfn.components.dry}
    verified = {}
    for pid, shore in shores.items():
        support = original['pieces'][pid]
        if support['kind'] != 'shore':
            raise ArithmeticError('Expected an original wet–dry polygon')
        polygon = [point(list(map(F, p))) for p in support['polygon_nm']]
        for plane in limits:
            polygon = _clip_polygon(polygon, plane)
        area2 = _area2(polygon)
        if (
            set(polygon) != {point(list(map(F, p))) for p in shore['polygon_nm']}
            or area2 != F(shore['area_squared_nm4'])
            or area2 <= 0
        ):
            raise ArithmeticError('Independently clipped shore differs')
        tid = shore['wet_tetrahedron_id']
        expected = original['cells'][tid]['atom_indices']
        witness = point(list(map(F, shore['wet_carrier_witness_nm'])))
        if (
            not contains(Tetrahedron(tuple(atoms[i] for i in expected)), witness)
            or not point_is_free(model, witness)
            or any(
                sum(x * v for x, v in zip(witness, p[:3], strict=True)) > p[3]
                for p in limits
            )
            or shore['dry_tetrahedron_id'] not in banks[shore['dry_component_id']]
        ):
            raise ArithmeticError('The structural shore lost its wet or dry support')
        verified[pid] = dict(shore, area=_bounds(shore['area']))
    return verified


def _observe(topo, parent, model, station, window, backend, reference):
    axis, lo, hi = window
    n = tuple(int(i == axis) for i in range(3))
    limits = tuple(_quantity([v * a for v in n]) for a in (lo, hi))
    before = _snapshot(topo)
    start = perf_counter()
    result = topo.get_feature_section_access(
        parent.feature_id,
        _quantity(station),
        n,
        slab_limits=limits,
        include_boundary=True,
        backend=backend,
    )
    elapsed = perf_counter() - start
    if 'boundary' not in result or _snapshot(topo) != before:
        raise ArithmeticError('Missing boundary or changed captured support')
    boundary = result['boundary']
    rows = boundary['wall']['atoms']
    if rows.keys() != reference.keys():
        raise ArithmeticError('The wall atom inventory differs from the checked area')
    atoms = {a.source_id: a for a in model.atoms}
    for site, row in rows.items():
        r = atoms[site].radius
        if not agree(_interval(_bounds(row['wall'])), reference[site]) or not agree(
            _interval(_bounds(row['contact'])),
            reference[site] * _exact((r / (r + model.probe)) ** 2),
        ):
            raise ArithmeticError(
                'Expanded or atomic wall differs from independent area'
            )
    shores = _verify_shores(topo, parent, model, _cuts(*window), boundary['shores'])
    print(
        f'{parent.feature_id} {window} query={elapsed:.4f}s '
        f'wall_atoms={len(rows)} shores={len(shores)} banks={len(boundary["dry_banks"])}',
        flush=True,
    )
    piece = result['pieces'][result['selected_piece_id']]
    return dict(
        model_sha256=model.digest,
        feature_id=parent.feature_id,
        state=before,
        position_nm=result['position_nm'],
        slab=result['slab'],
        caps_reached=piece['caps_reached'],
        opening_ids=sorted(piece['openings']),
        status=result['status'],
        wall=_bounds(boundary['wall']['wall']),
        contact=_bounds(boundary['wall']['contact']),
        atoms={
            i: dict(
                wall=_bounds(row['wall']),
                contact=_bounds(row['contact']),
                incident_dry_bank_ids=row['incident_dry_bank_ids'],
            )
            for i, row in rows.items()
        },
        shores=shores,
        dry_banks={
            bid: dict(row, shore_area=_bounds(row['shore_area']))
            for bid, row in boundary['dry_banks'].items()
        },
        dry_adjacency=boundary['dry_adjacency'],
    )


def _single_parent(topo):
    (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
    return parent


def replay(backend: Literal['python', 'rust']) -> dict:
    """Reproduce clipped measurements and compare against independent geometry."""
    local._checked_bytes(PROTOCOL, PROTOCOL_SHA)
    crossing, _, _ = inputs('four_arm_crossing')
    crossing = crossing.with_center_hull()
    topo, _, (parent,), _ = _capture(crossing, backend)
    prepared = _prepare(crossing, topo.dfnd)
    rows = {}
    for label, lo in (('narrow', F('.039')), ('wide', F('.030'))):
        window = (0, lo, F('.050'))
        reference = _band_atoms(crossing, prepared, window, label == 'narrow')
        rows[f'crossing_{label}'] = _observe(
            topo, parent, crossing, (F('.04'), 0, 0), window, backend, reference
        )

    lattice = model_at(3)
    lanes = json.loads(
        gzip.decompress(local._checked_bytes(LATTICE / 'lanes_v1.json.gz', LANES_SHA))
    )
    topo, _, (parent,), _ = _capture(lattice, backend)
    window = (0, F(-3, 16), F(3, 16))
    reference = {int(i): _interval(v) for i, v in lanes['bins']['++']['walls'].items()}
    rows['lattice_lane'] = _observe(
        topo, parent, lattice, (0, F(1, 4), F(1, 4)), window, backend, reference
    )

    for case, axis in ((local.TUBE, 2), (local.GROOVE, 0)):
        original = local.model_for(case, 1.4)
        topo, _, model = _receive(case, 1.4, backend, original)
        model = model.with_center_hull()
        window = (axis, F(-3, 20), F(3, 20))
        path = local.tube_path(model) if case == local.TUBE else []
        station = local.station_positions(case, path)[3]
        reference = _band_atoms(model, _prepare(model, topo.dfnd), window, False)
        rows[case] = _observe(
            topo, _single_parent(topo), model, station, window, backend, reference
        )
        if case == local.GROOVE:
            data = topo.dfnd
            network = data.network
            query = data.dfn.query.replace(dry_adjacency='positive_area')
            raw = network.get_topography(query=query, backend=backend, min_size=0)
            alternate = _topography_from_dfnd_result(None, network, raw)
            row = _observe(
                alternate,
                _single_parent(alternate),
                model,
                station,
                window,
                backend,
                reference,
            )
            fields = (
                'polygon_nm',
                'area_squared_nm4',
                'dry_tetrahedron_id',
                'wet_tetrahedron_id',
            )
            if {k: [v[f] for f in fields] for k, v in row['shores'].items()} != {
                k: [v[f] for f in fields] for k, v in rows[case]['shores'].items()
            }:
                raise ArithmeticError(
                    'Dry grouping changed the structural shore geometry'
                )
            rows[f'{case}_positive_area'] = row
    return dict(
        schema='topomt.benchlab.slab-boundary/1',
        protocol_sha256=PROTOCOL_SHA,
        cases=rows,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use an unused output path')
    _write(args.output, replay(args.backend))
