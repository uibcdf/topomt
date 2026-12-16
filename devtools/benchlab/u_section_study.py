"""Replay in-plane exits against native openings, Topography and checked power cells."""

import argparse
from fractions import Fraction as F
from importlib.metadata import version
from pathlib import Path
from typing import Literal

from devtools.benchlab import u_section_reference as ref
from devtools.benchlab.catalog_topology import _check_public
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.four_window_chamber_reference import _measure_with_context
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.shape_study import locate
from devtools.benchlab.square_window_native import _match_nodes_and_patches
from devtools.benchlab.transverse_exits import section
from devtools.reference_validator.model import Model, point
from topomt.dfnd.api import _topography_from_dfnd_result


def _cut(model, data, stations, normal):
    row = section(model, stations, normal)
    row['stations_nm'] = {k: list(map(str, p)) for k, p in stations.items()}
    row['normal'] = list(normal)
    graph = data.dfn.region_graph
    for w in row['boundary']:
        p = point(list(map(F, w['point_nm'])))
        oid = _opening(graph, locate(data, p))
        if oid is None:
            raise ValueError('Section boundary witness missed a native opening')
        w['opening'] = oid
    row['present'] = sorted({w['opening'] for w in row['boundary']})
    row['reachable'] = {
        key: sorted({w['opening'] for w in row['boundary'] if w['piece'] == label})
        for key, label in row['stations'].items()
    }
    return row


def observe(
    model: Model,
    planes: dict,
    backend: Literal['python', 'rust'],
    *,
    physical: dict | None = None,
) -> tuple[dict, dict]:
    """Use only the model, strict DFN, station positions and normals for measurement."""
    network, raw = native_result(model, backend=backend)
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    cuts = {
        key: _cut(model, data, t['stations'], t['normal']) for key, t in planes.items()
    }
    _check_public(topo, graph)
    (parent,) = (f for f in topo.values() if f.feature_type != 'mouth')
    depth = topo.get_feature_depth_profile(parent.feature_id)
    patches = {o['id']: o['patch_ids'] for o in graph['openings']}
    if set(depth['openings']) != set(patches):
        raise ValueError('Public opening inventory changed')
    openings = []
    for oid, record in depth['openings'].items():
        if list(record['patch_ids']) != list(patches[oid]):
            raise ValueError('Public support changed')
        openings.append(
            dict(id=oid, patches=record['patch_ids'], mouth=record['mouth_id'])
        )
    return dict(
        parent=parent.feature_type,
        parent_id=parent.feature_id,
        result_key=depth['result_key'],
        component_key=depth['component_key'],
        node_witnesses=len(graph['nodes']),
        openings=openings,
        cuts=cuts,
        checked_ids=_match_nodes_and_patches(model, graph, physical)
        if physical is not None
        else {},
    ), data.attribution


def _compare(observed, targets, physical, checker):
    mapping = observed['checked_ids']
    labels = {
        name: mapping[loc['opening']] for name, loc in physical['locations'].items()
    }
    if len(set(labels.values())) != len(labels) or set(labels.values()) != set(
        mapping.values()
    ):
        raise ValueError('Distinct named openings required')
    for key, t in targets.items():
        cut = observed['cuts'][key]
        present = sorted(labels[k] for k in t['present'])
        reachable = {
            s: sorted(labels[k] for k in names) for s, names in t['reachable'].items()
        }
        if cut['present'] != present or cut['reachable'] != reachable:
            raise ValueError(f'Unexpected transverse access at {key}')
        if (
            'together' in t
            and (len(set(cut['stations'].values())) == 1) != t['together']
        ):
            raise ValueError(f'Unexpected transverse separation at {key}')
    points = [w for cut in observed['cuts'].values() for w in cut['boundary']]
    anchors = {str(i): point(list(map(F, w['point_nm']))) for i, w in enumerate(points)}
    checked = checker.query_anchors(anchors=anchors, pairs=[])
    if checked['topology_certificate_sha256'] != physical['topology_sha256']:
        raise ValueError('Independent topology changed')
    for i, w in enumerate(points):
        loc = checked['locations'][str(i)]
        if (
            loc['point_state'] != 'free'
            or mapping.get(loc['boundary_patch_id']) != w['opening']
        ):
            raise ValueError('Misassigned perimeter witness')
    return labels


def replay(name: str) -> dict:
    """Check every node, hull patch and planar destination on a single U variant."""
    source = ref.model(name)
    path = ref.path(source)
    anchors = dict(left=path[0], right=path[-1])
    if name == 'window':
        anchors['side'] = point([ref.SIDE, 0, F(3, 4)])
    physical, checker = _measure_with_context(source, anchors)
    if physical['regions'] != 1 or physical['openings'] != len(anchors):
        raise ValueError('Unexpected independent U topology')
    targets = ref.targets(name, source)
    row, python = observe(source, targets, 'python', physical=physical)
    labels = _compare(row, targets, physical, checker)
    other, rust = observe(source, targets, 'rust', physical=physical)
    if row != other:
        raise ValueError('Different strict DFND receiving')
    return dict(
        path_nm=[list(map(str, p)) for p in path],
        physical=physical,
        labels=labels,
        thresholds=ref.thresholds(source) if name == 'window' else {},
        observed=row,
        scientific_attribution=dict(python=python, rust=rust),
    )


def survey() -> dict:
    """Collect both complete receipts in a portable record."""
    return dict(
        schema='topomt.benchlab.u-sections/1',
        protocol_sha256=ref.PROTOCOL,
        parent_sha256=ref.RECEIPT,
        scipy=version('scipy'),
        cases={k: replay(k) for k in ref.CASES},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new file for each observation')
    _write(args.output, survey())
