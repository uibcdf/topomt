"""Identify transverse outlets and their 3D owners along the recovered bend."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from importlib.metadata import version
from itertools import pairwise
from pathlib import Path
from typing import Literal

from devtools.benchlab import aperture_study as aperture
from devtools.benchlab import catalog_topology as catalog
from devtools.benchlab import centering_study as center
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.bend_section_reference import CellSections, CheckedCut
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.shape_study import locate
from devtools.benchlab.u_section_study import _cut
from devtools.reference_validator.model import Model, point, record_digest
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.geometry import segment_is_free

PLAN = Path(__file__).resolve().parents[2] / 'devguide/DFND/bend_sections_protocol.md'
PROTOCOL = '0040f0aca5739c9a4946e425379175d92b5eb5e96c5c83b75a39f77a5f68bd56'
APERTURES = '3994f639ffc5296b140a535f304a5bcefe20183e399c5183f63cf2d77054846a'


def _point(row):
    return point(list(map(F, row)))


def inputs() -> tuple[Model, dict, list[dict]]:
    """Rebuild matched tangent pairs and bind the original 30 planes to their archive."""
    if sha256(PLAN.read_bytes()).hexdigest() != PROTOCOL:
        raise ValueError('Changed bend protocol')
    center.sources()
    model = center.bend_model()
    route = _read(aperture.CASE / 'interior_bound_v1.json.gz', aperture.BEND)
    saved = _read(aperture.CASE / 'apertures_bend_v1.json.gz', APERTURES)
    cuts = saved['results']
    path = center._path(route['metrics'])
    if (
        len(path) != 45
        or not all(segment_is_free(model, a, b) for a, b in pairwise(path))
        or saved['parent_sha256'] != aperture.BEND
        or model.digest != cuts['model_sha256']
        or model.digest != route['model_sha256']
        or cuts['key'] != route['key']
    ):
        raise ValueError('Unmatched route and aperture source')
    previous = {(c['i'] * 16, c['span']): c for c in cuts['sections']}
    stations = aperture.sample(path, 256)
    planes = []
    for i in (1, *range(16, 256, 16), 255):
        for span in (1, 2):
            s = stations[i]
            record = dict(
                position_nm=list(map(str, s['position'])),
                arc_nm=s['arc_nm'],
                parameter=str(s['parameter']),
                normal=list(aperture.normal(stations, i, 16 * span)),
            )
            old = previous.pop((i, span)) if i % 16 == 0 else None
            if old and any(old[key] != value for key, value in record.items()):
                raise ValueError('Archived section position or orientation changed')
            planes.append(
                dict(
                    fraction=str(F(i, 256)),
                    half_span=str(F(span, 16)),
                    archive=old,
                    **record,
                )
            )
    if previous:
        raise ValueError('Unmatched archived planes')
    return model, route, planes


def match(
    raw: dict,
    station: tuple,
    check: CheckedCut,
    owners: list[str],
    patches: dict[int, str],
) -> list[dict]:
    """Require a bijection of pieces and agreement on every 3D owner and reachable outlet."""
    order = [check.locate(_point(p)) for p in raw['pieces']]
    if sorted(order) != list(range(len(check.parts))):
        raise ValueError('Planar pieces differ')
    if order[raw['stations']['route']] != check.locate(station):
        raise ValueError('Selected station differs')
    found: list[set[int]] = [set() for _ in order]
    for w in raw['boundary']:
        if check.locate(_point(w['point_nm'])) != order[w['piece']]:
            raise ValueError('Perimeter witness belongs to another piece')
        found[w['piece']].add(w['opening'])
    parts = []
    for i, k in enumerate(order):
        target = check.parts[k]
        if target['region'] != owners[i]:
            raise ValueError('Different 3D owner for the planar piece')
        if {patches[oid] for oid in found[i]} != set(target['openings']):
            raise ValueError('Unmatched physical opening')
        parts.append(
            dict(
                witness_nm=raw['pieces'][i],
                region=owners[i],
                openings=sorted(found[i]),
                reference_piece=k,
            )
        )
    return parts


def _native(model, route, backend: Literal['python', 'rust']):
    receipt = catalog.read_reference(center.CASE)
    (profile,) = [p for p in receipt['profiles'] if p['probe_angstroms'] == 1.4]
    topo = catalog.run(center.CASE, 1.4, backend=backend)
    catalog.inspect(topo, receipt, profile)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    if data.dfn.parameters['result_key'] != route['key']:
        raise ValueError('Route belongs to a different DFN')
    graph = data.dfn.region_graph
    parents = {}
    for feature in topo.values():
        if feature.feature_type == 'mouth':
            continue
        depth = topo.get_feature_depth_profile(feature.feature_id)
        (owner,) = [
            c
            for c in graph['components']
            if c['component_key'] == depth['component_key']
        ]
        if set(depth['openings']) != set(owner['opening_ids']):
            raise ValueError('Parent opening inventory differs')
        outlets = {}
        for oid, item in depth['openings'].items():
            if list(item['patch_ids']) != list(graph['openings'][oid - 1]['patch_ids']):
                raise ValueError('Public opening support differs')
            outlets[str(oid)] = dict(mouth=item['mouth_id'], patches=item['patch_ids'])
        parents[owner['id']] = dict(
            family=feature.feature_type,
            id=feature.feature_id,
            component_key=depth['component_key'],
            openings=outlets,
        )
    return data, parents, profile


def _bind(solver, data, parents, path):
    graph = data.dfn.region_graph
    checked = solver.checker
    counts = check_witness_partitions(graph, checked)
    anchors = {'start': path[0], 'end': path[-1]}
    for op in graph['openings']:
        anchors[str(op['id'])] = _point(
            graph['patches'][op['patch_ids'][0]]['witness_nm']
        )
    locations = checked.query_anchors(anchors=anchors, pairs=[])['locations']
    regions: dict[int, str] = {}
    patches = {}
    for op in graph['openings']:
        oid = op['id']
        loc = locations[str(oid)]
        patches[oid] = loc['boundary_patch_id']
        if regions.setdefault(op['component_id'], loc['region_id']) != loc['region_id']:
            raise ValueError('An opening changed region')
    if len(set(regions.values())) != 2 or len(set(patches.values())) != 3:
        raise ValueError('Unexpected physical partition')
    for end in ('start', 'end'):
        loc = locate(data, anchors[end])
        oid = _opening(graph, loc)
        if (
            parents[loc['component_id']]['family'] != 'channel'
            or oid is None
            or patches[oid] != locations[end]['boundary_patch_id']
        ):
            raise ValueError('Terminal correspondence changed')
    if locations['start']['boundary_patch_id'] == locations['end']['boundary_patch_id']:
        raise ValueError('Repeated terminal')
    return counts, regions, patches


def _measure(model, data, path, plane, solver, regions, patches, channel):
    station = _point(plane['position_nm'])
    n = tuple(plane['normal'])
    check = solver.cut(station, n)
    raw = _cut(model, data, {'route': station}, n)
    owners = [regions[locate(data, _point(p))['component_id']] for p in raw['pieces']]
    parts = match(raw, station, check, owners, patches)
    selected = raw['stations']['route']
    if parts[selected]['region'] != channel:
        raise ValueError('Route station left its channel')
    hits = aperture.intersections(check, path)
    order = [p['reference_piece'] for p in parts]
    for hit in hits:
        hit['patch'] = order.index(hit['patch'])
    if not any(
        h['patch'] == selected and h['parameter'] == plane['parameter'] for h in hits
    ):
        raise ValueError('The route misses its station')
    record = plane.copy()
    old = record.pop('archive')
    if old:
        if (
            raw['pieces'] != [p['witness_nm'] for p in old['parts']]
            or selected != old['selected']
            or old['hits'] != hits
        ):
            raise ValueError('Unmatched archived aperture')
        for p, before in zip(parts, old['parts'], strict=True):
            p['area_nm2'] = before['area_nm2']
    same = sorted(
        {oid for p in parts if p['region'] == channel for oid in p['openings']}
    )
    return dict(
        **record,
        selected=selected,
        parts=parts,
        hits=hits,
        boundary=raw['boundary'],
        present=raw['present'],
        channel_openings=same,
        reachable=parts[selected]['openings'],
    )


def survey(certificate: Path | None = None) -> dict:
    """Verify both strict graphs and check every cut on their common geometry."""
    model, route, planes = inputs()
    data, parents, profile = _native(model, route, 'python')
    other, public, _ = _native(model, route, 'rust')
    if parents != public or data.dfn.region_graph != other.dfn.region_graph:
        raise ValueError('Strict backends disagree')
    proof = (
        json.loads(certificate.read_bytes())
        if certificate
        else topology_certificate(model)
    )
    digest = record_digest(proof)
    if digest != profile['certificate_sha256']:
        raise ValueError('Different topology certificate')
    solver = CellSections(model, proof)
    path = center._path(route['metrics'])
    counts, regions, patches = _bind(solver, data, parents, path)
    for cid, parent in parents.items():
        parent['region'] = regions[cid]
        for key, o in parent['openings'].items():
            o['physical'] = patches[int(key)]
    channel = regions[route['passage']['component']]
    cuts = []
    for plane in planes:
        cuts.append(
            _measure(model, data, path, plane, solver, regions, patches, channel)
        )
        if len(cuts) % 8 == 0:
            print('checked planes', len(cuts), flush=True)
    return dict(
        schema='topomt.benchlab.bend-sections/1',
        protocol_sha256=PROTOCOL,
        route_sha256=aperture.BEND,
        apertures_sha256=APERTURES,
        certificate_sha256=digest,
        model_sha256=model.digest,
        result_key=route['key'],
        scipy=version('scipy'),
        counts=counts,
        parents=list(parents.values()),
        cuts=cuts,
        scientific_attribution=dict(python=data.attribution, rust=other.attribution),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--certificate', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a fresh destination for the receipt')
    _write(args.output, survey(args.certificate))
