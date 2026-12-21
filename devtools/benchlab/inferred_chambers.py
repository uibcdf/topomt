"""Measure the two physical rooms delimited by a predicted axial throat."""

import argparse
from collections.abc import Mapping
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from typing import Any, Literal

from devtools.benchlab import throat_volumes as tube
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_extent_audit import TUBE
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.regional_volumes import regional_volumes
from devtools.reference_validator.model import Box, Model, point
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.data import DFNDData
from topomt.dfnd.identity import _digest

PROTOCOL = 'dd82c444b2bf177fff681e0426338831cd9f5f50eb6a76b2899895e990cf5e86'


def plane_from_throat(row: Mapping[str, Any]) -> F:
    """Read the normal section of a located throat in the straight tube."""
    if row['status'] != 'located':
        raise ValueError('A resolved axial throat is required')
    start, end = (point(tuple(map(F, v))) for v in row['axis_nm'])
    neck = point(tuple(map(F, row['throat']['position_nm'])))
    if start[1:] != end[1:] or start[1:] != neck[1:] or not start[0] < neck[0] < end[0]:
        raise ValueError('Expected an interior throat along the first coordinate')
    return neck[0]


def _openings(model, graph, plane, regions):
    coordinates = {atom.source_id: atom.center[0] for atom in model.atoms}
    result = {}
    for opening in graph['openings']:
        patches = [graph['patches'][pid] for pid in opening['patch_ids']]
        atoms = {i for patch in patches for i in patch['atom_indices']}
        signs = {coordinates[i] < plane for i in atoms}
        if len(signs) != 1 or any(coordinates[i] == plane for i in atoms):
            raise ArithmeticError('An original opening intersects the candidate cut')
        side = 'left' if signs.pop() else 'right'
        incident = {rid for patch in patches for rid in patch['region_ids']}
        if side in result or not incident or not incident <= regions[side]:
            raise ArithmeticError('Opening incidence does not match the clipped volume')
        result[side] = dict(
            id=opening['id'],
            component_id=opening['component_id'],
            patch_ids=opening['patch_ids'],
            region_ids=sorted(incident),
        )
    if set(result) != set(tube.SIDES):
        raise ArithmeticError('Each clipped side needs its own hull opening')
    return result


def _measure(model, data, selector, recorded, closed, dry):
    _check_model(data, model)
    graph = data.dfn.region_graph
    key = data.dfn.parameters['result_key']
    if key != recorded['key'] or model.digest != recorded['model_sha256']:
        raise ValueError('The captured model differs from the frozen reference')
    carriers = {
        str(i): cell['atom_indices']
        for cell in graph['cells']
        for i in cell['region_ids']
    }
    if carriers != recorded['carriers']:
        raise ArithmeticError('The captured wet carrier identities changed')
    x = F(selector['plane_nm'])
    lo, hi = model.domain.lower, model.domain.upper
    domains = {
        'left': Box(lo, point((x, *hi[1:]))),
        'right': Box(point((x, *lo[1:])), hi),
    }
    refs = recorded['reference']
    for side, box in domains.items():
        proof = refs[side]
        if (
            proof['model_sha256'] != replace(model, domain=box).digest
            or proof['regions'] != 1
            or proof['openings'] != 2 - closed
            or proof['locations']['throat']['free'] == closed
        ):
            raise ArithmeticError('The clipped room and independent reference differ')
    totals, nodes, positive = {}, {}, {}
    for side, domain in {'whole': None, **domains}.items():
        total, rows = regional_volumes(model, graph, domain)
        expected = recorded['nodes_nm3'][side]
        if set(expected) != {str(i) for i in rows}:
            raise ArithmeticError('The clipped result omitted or added a wet region')
        for i, interval in rows.items():
            tube.common(interval, tube._interval(expected[str(i)]))
            if interval.lower <= 0 < interval.upper:
                raise ArithmeticError('The side of a wet region has unresolved volume')
        totals[side] = tube._save(total)
        nodes[side] = {str(i): tube._save(v) for i, v in rows.items()}
        positive[side] = {i for i, v in rows.items() if v.lower > 0}
    openings = _openings(model, graph, x, positive)
    if (
        not closed
        and [openings[side]['id'] for side in tube.SIDES] != selector['opening_ids']
    ):
        raise ArithmeticError('The rooms do not lead to the chord endpoints')
    for side, opening in openings.items():
        if sorted(opening['region_ids']) != recorded['terminals'][side]:
            raise ArithmeticError('A clipped side lost its original terminal regions')
        if (
            closed
            and set(graph['components'][opening['component_id'] - 1]['region_ids'])
            != (positive[side])
        ):
            raise ArithmeticError('A separated DFN component exceeds its clipped side')
    shared = sorted(positive['left'] & positive['right'])
    if shared != recorded['crossing'] or len(graph['components']) != 1 + closed:
        raise ArithmeticError('The expected graph split or crossing carrier differs')
    agreed = tube.reconcile([dict(totals_nm3=totals, nodes_nm3=nodes, reference=refs)])
    return dict(
        key=key,
        model_sha256=model.digest,
        dry_key=_digest('dry', dry),
        plane_nm=selector['plane_nm'],
        plane_source='last_connected_plane' if closed else 'axial_throat',
        selector=selector,
        shared_regions=shared,
        carriers=carriers,
        sides={
            side: dict(
                volume_nm3=agreed['volumes_nm3'][side],
                regions_nm3={
                    str(i): nodes[side][str(i)] for i in sorted(positive[side])
                },
                opening=openings[side],
                reference_region_count=refs[side]['regions'],
                reference_topology_sha256=refs[side]['topology_sha256'],
                reference_volume_sha256=refs[side]['volume_certificate_sha256'],
            )
            for side in tube.SIDES
        },
        volume_nm3=agreed['volumes_nm3']['whole'],
    )


def _mesh(model: Model, reference: dict, plane_nm: str, backend):
    network, initial = native_result(model, backend=backend)
    query = DFNDData(network, initial).dfn.query
    rows: dict[str, dict] = {}
    for state in tube.STATES:
        probe = reference['probes_nm'][state]
        result = (
            initial
            if state == 'start'
            else network.get_topography(
                query=query.replace(probe_radius=probe),
                min_size=0,
                backend=backend,
                workers=1,
            )
        )
        closed = state == 'upper'
        if closed:
            selector = rows['lower']['selector']
            captured = DFNDData(network, result)
        else:
            topo = _topography_from_dfnd_result(None, network, result)
            captured = getattr(topo, 'dfnd')
            (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
            row = topo.get_feature_axial_throat(parent.feature_id)
            throat = row['throat']
            if throat is None:
                raise ArithmeticError(
                    f'The tube has no resolved throat: {row["reason"]}'
                )
            selector = dict(
                plane_nm=str(plane_from_throat(row)),
                position_nm=throat['position_nm'],
                axis_nm=row['axis_nm'],
                feature_id=row['feature_id'],
                result_key=row['result_key'],
                mesh_key=row['mesh_key'],
                opening_ids=row['opening_ids'],
            )
        if selector['plane_nm'] != plane_nm:
            raise ArithmeticError('The inferred cut differs from the independent plane')
        rows[state] = _measure(
            replace(model, probe=F(probe)),
            captured,
            selector,
            reference['meshes'][str(len(model.atoms))]['states'][state],
            closed,
            result['dry'],
        )
    return rows


def study(name: str, *, backend: Literal['python', 'rust']) -> dict:
    """Predict the cut on both meshes and compare with the frozen side volumes."""
    if (
        sha256((tube.CASE / 'inferred_chambers_protocol.md').read_bytes()).hexdigest()
        != PROTOCOL
    ):
        raise ValueError('The registered chamber inference protocol changed')
    archive = _read(tube.CASE / 'throat_volumes_v1.json.gz', TUBE)
    reference = archive['cases'][name]
    original, buried = tube.parent.fixture(name), tube.ref.fixture(name)
    tube.ref.central_cell(buried)
    if original.atoms != buried.atoms[:16] or original.domain != buried.domain:
        raise ValueError('The paired meshes must represent the same steric model')
    meshes = {
        str(len(model.atoms)): _mesh(model, reference, archive['plane_nm'], backend)
        for model in (original, buried)
    }
    agreement = {
        state: {
            side: tube._save(
                tube.common(
                    *(
                        tube._interval(rows[state]['sides'][side]['volume_nm3'])
                        for rows in meshes.values()
                    )
                )
            )
            for side in tube.SIDES
        }
        for state in tube.STATES
    }
    return dict(meshes=meshes, common_side_volumes_nm3=agreement)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--backend', choices=('python', 'rust'), default='python')
    args = parser.parse_args()
    _write(
        args.output,
        dict(
            schema='topomt.benchlab.inferred-chambers/1',
            protocol_sha256=PROTOCOL,
            clipped_reference_sha256=TUBE,
            cases={
                name: study(name, backend=args.backend)
                for name in ('throat_first', 'narrow_interval')
            },
        ),
    )
