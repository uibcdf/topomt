"""Replay a deep route, checked void ancestry and trusted local readback."""

import argparse
import gzip
import json
import pickle
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryFile

from devtools.benchlab import curved_depressions as bends
from devtools.benchlab import well_collar as wells
from devtools.benchlab.bent_course_recovery import _fractions, _receive
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.mouth_frame import _rectangular_face
from devtools.benchlab.probe_radius_tree import probe_radius_tree
from devtools.benchlab.shallow_section_routes import _section
from devtools.benchlab.tube_core_fields import fixture as axial_tube
from devtools.benchlab.wall_rays import along
from devtools.benchlab.well_volume_partition import LATER, descendant_ids
from devtools.benchlab.wet_morphology_controls import rectangle_distance_squared
from devtools.reference_validator.verify.geometry import contains
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core.probe_regions import ProbeAtlas

RADII = (wells.BASE, wells.MID, wells.INTERLAYER, LATER)


def _restore(topo):
    # Trusted, in-process local snapshot. No provider or external file is loaded.
    with TemporaryFile() as handle:
        pickle.dump(topo, handle)
        handle.seek(0)
        return pickle.load(handle)


def _route_view(topo, parent: str, path: list) -> dict:
    report = topo.get_feature_route_clearance(parent, puw.quantity(path, 'nm'))
    if report['status'] != 'measured' or report['endpoint_opening_ids'] != [[], []]:
        raise ArithmeticError('The route lost its original finite interior')
    return dict(
        result_key=report['result_key'],
        status=report['status'],
        capacity_nm=list(map(str, wells._bounds(report['capacity_interval'], 'nm'))),
        limiting_positions=report['limiting_positions'],
    )


def _deep() -> tuple[dict, dict]:
    model = bends.fixture('deep')
    topo, _, graph, component, _ = _receive(wells.build_network(model), model)
    (parent,) = [f for f in topo.values() if f.feature_type == 'pocket']
    (opening,) = component['opening_ids']
    mouth = topo.get_feature_depth_profile(parent.feature_id)['openings'][opening][
        'mouth_id'
    ]
    frame = _rectangular_face(model, graph, graph['openings'][opening - 1]['patch_ids'])
    if frame is None:
        raise ValueError('The deep-cut control requires its original upper plane')
    corners, _, normal = frame
    atlas = ProbeAtlas(
        [a.center for a in model.atoms],
        [a.radius for a in model.atoms],
        model.probe,
    )
    start = model.probe / 2
    depth = 10 * model.probe
    seed, _, _ = _section(atlas, corners, normal, start)
    if len(seed) < 2:
        raise ArithmeticError(
            'The shallow interior section did not yield a seed course'
        )
    path = [along(p, normal, depth - start) for p in seed]
    minimum = None
    for (a, b), (c, d) in zip(pairwise(seed), pairwise(path), strict=True):
        if not all(contains(model.domain, p) for p in (a, b, c, d)):
            raise ArithmeticError('An endpoint of the ribbon lies outside the hull')
        nearest = min(
            rectangle_distance_squared(atom.center, a, b, c)
            - (atom.radius + model.probe) ** 2
            for atom in model.atoms
        )
        minimum = nearest if minimum is None else min(minimum, nearest)
    if minimum is None or minimum <= 0:
        raise ArithmeticError(
            'The continuous ribbon does not clear all the expanded atoms'
        )
    baseline = _route_view(topo, parent.feature_id, path)
    restored = _restore(topo)
    use_pm = puw.context(standard_units=['pm', 'fs', 'radians'])
    with use_pm:
        replay = _route_view(restored, parent.feature_id, path)
    support = [parent.feature_id, mouth]
    if (
        topo.to_records() != restored.to_records()
        or baseline != replay
        or any(
            topo.get_feature_spatial_support(k)
            != restored.get_feature_spatial_support(k)
            for k in support
        )
    ):
        raise ArithmeticError(
            'The snapshot did not preserve the original support and witnesses'
        )
    geometry = dict(
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        seed_depth_nm=str(start),
        depth_nm=str(depth),
        inner_route_status=baseline['status'],
        ribbon_margin_nm2=str(minimum),
        path_nm=[list(map(str, p)) for p in path],
        coverage_at_one_radius=_fractions(path, model.probe)['1'],
    )
    return geometry, dict(
        result_key=baseline['result_key'],
        snapshot_preserves_support=True,
        snapshot_preserves_route=True,
        parent=parent.feature_id,
        mouth=mouth,
        source_atom_indices=sorted(
            {a for row in baseline['limiting_positions'] for a in row['atom_indices']}
        ),
    )


def _well(case: str) -> dict:
    model = wells.fixture(case)
    network = wells.build_network(model)
    topo, data, _, root, _ = _receive(network, model)
    archive = wells.CASE / f'{case}_volume_partition_v1.json.gz'
    with gzip.open(archive, 'rt') as stream:
        reference = json.load(stream)['selections']['initial_pocket']
    ref_cuts = {F(r['probe_nm']): r for r in reference['cuts']}
    tree = probe_radius_tree(
        data,
        puw.quantity(RADII, 'nm'),
        anchors={name: puw.quantity(p, 'nm') for name, p in wells.ANCHORS.items()},
        backend='python',
    )
    root_key = data.dfn.parameters['result_key']
    selected = descendant_ids(tree, root_key, root['id'])
    base = wells._bounds(topo.get_center_volume_balance()['fit']['interval'], 'nm**3')
    rows = {}
    for cut in tree['levels']:
        radius, key = F(cut['probe_radius_nm']), cut['result_key']
        if selected[key] != {r['id'] for r in cut['regions']}:
            raise ArithmeticError('A descendant escaped the measured original support')
        if key == root_key:
            current = topo
        else:
            raw = network.get_topography(
                query=DFNDQuery(
                    probe_radius=float(radius),
                    connectivity_policy='shared_faces',
                    dry_adjacency='positive_area',
                ),
                min_size=0,
                workers=1,
                backend='python',
            )
            current = _topography_from_dfnd_result(None, network, raw)
        summary = current.get_center_volume_balance()
        parts = {
            name: wells._bounds(summary[name]['interval'], 'nm**3')
            for name in ('fit', 'ocean', 'enclosed')
        }
        for name, ref_name in (('ocean', 'open'), ('enclosed', 'enclosed')):
            if not wells._overlap(
                parts[name], ref_cuts[radius]['reference_nm3'][ref_name]
            ):
                raise ArithmeticError(
                    'Replayed volume differs from the independent bound'
                )
        checks = {}
        for name, p in wells.ANCHORS.items():
            got = cut['anchors'][name]
            ref = wells.anchor_reference(replace(model, probe=radius), case, p)
            if got['access'] != ref['access']:
                raise ArithmeticError(
                    'A selected anchor differs from the independent escape proof'
                )
            checks[name] = dict(access=got['access'], component_id=got['component_id'])
        enclosed = parts['enclosed']
        rows[radius] = dict(
            probe_nm=str(radius),
            result_key=key,
            anchor_checks=checks,
            descendants=[
                dict(
                    feature_id=v['feature_id'],
                    component_key=v['component_key'],
                    region_ids=v['region_ids'],
                    opening_ids=v['opening_ids'],
                )
                for v in summary['components'].values()
            ],
            enclosed_components=sum(
                not v['opening_ids'] for v in summary['components'].values()
            ),
            volume_nm3={name: list(map(str, v)) for name, v in parts.items()},
            enclosed_fraction=list(
                map(str, (enclosed[0] / base[1], enclosed[1] / base[0]))
            ),
        )
    return dict(
        reference_sha256=sha256(archive.read_bytes()).hexdigest(),
        original_volume_nm3=list(map(str, base)),
        root_result_key=root_key,
        middle=rows[wells.MID],
        later=rows[wells.INTERLAYER],
        cuts=[rows[r] for r in sorted(rows)],
    )


def _axial_children() -> dict:
    source = axial_tube(0.215, 'buried')
    topo, _, (parent,), _ = _capture(source, 'python')
    parent_id = parent.feature_id
    children = topo.register_axial_chambers(parent_id, backend='python')
    relations = topo.get_part_of_relations(parent_id)
    restored = _restore(topo)
    if (
        len(children) != 2
        or {r.child_id for r in relations} != set(children)
        or len({r.child_support.key for r in relations}) != 2
        or relations != restored.get_part_of_relations(parent_id)
        or topo.to_records() != restored.to_records()
        or any(
            restored.get_feature_spatial_support(r.child_id) != r.child_support
            for r in relations
        )
    ):
        raise ArithmeticError(
            'A qualified child lost its spatial support after readback'
        )
    return dict(
        result_key=topo.dfnd.dfn.parameters['result_key'],
        parent=parent_id,
        children=list(children),
        part_of_preserved=True,
        relations=[
            dict(
                child=r.child_id,
                support_key=r.child_support.key,
                mouth=r.mouth_id,
                portal=r.portal_id,
                volume_nm3=list(r.volume_interval_nm3),
            )
            for r in relations
        ],
    )


def study() -> dict:
    """Replay the complementary course, support and registry controls."""
    deep, capture = _deep()
    return dict(
        schema='topomt.benchlab.wet-route-and-lineage/1',
        deep_route=deep,
        public_readback=capture,
        wells={case: _well(case) for case in wells.CASES},
        registered_child_readback=_axial_children(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())
