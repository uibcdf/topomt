"""Receive the fixed square entrance through strict DFND and Topography."""

import argparse
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path
from typing import Literal

from devtools.benchlab import square_window_reference as ref
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.local_exit_study import _opening_at
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.reference_validator.model import Tetrahedron, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result

REFERENCE = '5f8fcb6591bddea491334c0073cbf70237b20df880e37514e50a75b309b75711'


def reference() -> dict:
    """Require the independent record committed before DFND receiving."""
    raw = (ref.CASE / 'reference_v1.json').read_bytes()
    if sha256(raw).hexdigest() != REFERENCE:
        raise ValueError('The independent square-window receipt changed')
    return json.loads(raw)


def _match_nodes_and_patches(model, graph, physical):
    checker = CheckedTopology(model, topology_certificate(model))
    (region,) = physical['incidence']
    (component,) = graph['components']
    points = [(f'n{n["id"]}', n) for n in graph['nodes']]
    points.extend((f'p{p["id"]}', p) for p in graph['patches'] if p['on_hull'])
    locations = {}
    for start in range(0, len(points), 32):
        anchors = {
            key: point([F(x) for x in item['witness_nm']])
            for key, item in points[start : start + 32]
        }
        report = checker.query_anchors(anchors=anchors, pairs=[])
        if report['topology_certificate_sha256'] != physical['topology_sha256']:
            raise ValueError(
                'The checked topology differs from the independent receipt'
            )
        locations.update(report['locations'])
    if any(
        loc['point_state'] != 'free' or loc['region_id'] != region
        for loc in locations.values()
    ):
        raise ValueError('A native witness missed the checked region')
    mapping = {}
    covered = []
    for opening in graph['openings']:
        ids = opening['patch_ids']
        (target,) = {locations[f'p{i}']['boundary_patch_id'] for i in ids}
        if opening['component_id'] != component['id'] or target in mapping:
            raise ValueError('Opening ownership or grouping differs')
        mapping[target] = opening['id']
        covered.extend(ids)
    if set(mapping) != set(physical['incidence'][region]) or sorted(covered) != sorted(
        p['id'] for p in graph['patches'] if p['on_hull']
    ):
        raise ValueError('Incomplete or repeated physical opening support')
    return mapping


def _split_cells(source, graph):
    centers = {a.source_id: a.center for a in source.atoms}
    result = []
    for cell in graph['cells']:
        ids = cell['region_ids']
        if len(ids) < 2:
            continue
        # Restrict the domain while retaining every obstacle of the full query.
        vertices = tuple(centers[i] for i in cell['atom_indices'])
        local = replace(source, domain=Tetrahedron(vertices))
        checker = CheckedTopology(local, topology_certificate(local))
        anchors = {
            str(i): point(list(map(F, graph['nodes'][i]['witness_nm']))) for i in ids
        }
        report = checker.query_anchors(anchors=anchors, pairs=[])
        groups = {i: loc['region_id'] for i, loc in report['locations'].items()}
        if len(ids) != checker.result['n_components'] or set(groups.values()) != {
            r['region_id'] for r in checker.result['regions']
        }:
            raise ValueError('Native split differs from checked tetrahedron')
        result.append(
            dict(
                atoms=cell['atom_indices'],
                region_by_node=groups,
                topology_sha256=report['topology_certificate_sha256'],
            )
        )
    return result


def observe(
    variant: str, row: dict, backend: Literal['python', 'rust']
) -> tuple[dict, dict]:
    """Compare all native witnesses, six anchor positions and the public opening view."""
    source = ref.model(variant)
    physical = row['physical']
    if source.digest != physical['model_sha256']:
        raise ValueError('Different model for this reference')
    network, raw = native_result(source, backend=backend)
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, source)
    graph = data.dfn.region_graph
    mapping = _match_nodes_and_patches(source, graph, physical)
    _check_public(topo, graph)
    (parent,) = (f for f in topo.values() if f.feature_type != 'mouth')
    depth = topo.get_feature_depth_profile(parent.feature_id)
    if set(mapping.values()) != set(depth['openings']):
        raise ValueError('Incomplete public opening profile')
    for name, xyz in ref.anchors(source).items():
        loc = locate_anchor(data, puw.quantity(list(xyz), 'nm'), backend=backend)
        expected = physical['locations'][name]
        if (
            tuple(map(F, loc['anchor_nm'])) != xyz
            or (loc['fit'] == 'free') != expected['free']
        ):
            raise ValueError(f'Position or admissibility differs at {name}')
        if expected['free'] and _opening_at(loc) != mapping[expected['opening']]:
            raise ValueError(f'Opening mismatch at {name}')
    (component,) = data.dfn.components.wet
    openings = {}
    for rid, oid in mapping.items():
        view = depth['openings'][oid]
        openings[rid] = dict(id=oid, mouth=view['mouth_id'], patches=view['patch_ids'])
    return dict(
        result_key=depth['result_key'],
        component_key=depth['component_key'],
        node_witnesses=len(graph['nodes']),
        wet_cells=len(graph['components'][0]['tetrahedron_ids']),
        split_cells=_split_cells(source, graph),
        dry_components=len(data.dfn.components.dry),
        wall_faces=component.n_wall_faces,
        parent=parent.feature_type,
        parent_id=parent.feature_id,
        scope=getattr(parent, 'classification')['scope'],
        openings=openings,
        max_depth_hops=depth['max_depth_hops'],
    ), data.attribution


def survey() -> dict:
    """Preserve identical physical mappings and the scientific attribution of both runs."""
    rows = reference()['profiles']
    result = {}
    credits = {}
    for variant in ref.VARIANTS:
        observed, python = observe(variant, rows[variant], 'python')
        other, rust = observe(variant, rows[variant], 'rust')
        if observed != other:
            raise ValueError(f'Native backends disagree on {variant}')
        result[variant] = observed
        credits[variant] = {'python': python, 'rust': rust}
    return dict(
        schema='topomt.benchlab.square-window-dfnd/1',
        reference_sha256=REFERENCE,
        scipy=version('scipy'),
        query={
            'connectivity_policy': 'shared_faces',
            'dry_adjacency': 'face',
            'min_size': 0,
            'workers': 1,
        },
        profiles=result,
        scientific_attribution=credits,
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new file for each observation')
    _write(args.output, survey())
