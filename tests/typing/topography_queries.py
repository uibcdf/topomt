"""Positive public-call examples checked by the bounded mypy configuration."""

from collections.abc import Iterator, Mapping
from fractions import Fraction
from typing import Any, Literal, assert_type

from topomt.features.BaseFeature import BaseFeature, ShapeType
from topomt.topography.dry_relief_support import (
    DryReliefAssessment,
    DryReliefComparison,
    DryReliefDirectionComparison,
    DryReliefDiscovery,
)
from topomt.topography.interface_support import (
    ProjectedFootprintBoundaries,
    ProjectedFootprintTopology,
)
from topomt.topography.relations import InterfaceRealization
from topomt.topography.Topography import Topography


def section_query(topo: Topography, station: Any) -> None:
    section = topo.get_feature_section_partition(
        'CHA-1', station, (1, 0, 0), include_portal_area=True
    )
    if section['selected_portal'] is not None:
        patch = section['portals'][section['selected_portal']]
        assert_type(patch['area_interval'], tuple[Any, Any])
        assert_type(patch['area_status'], Literal['bounded', 'unresolved'])


def public_queries(topo: Topography, grouping: str | None, identifiers: bool) -> None:
    ids = topo.register_axial_chamber_chain('CHA-1')
    assert_type(ids, tuple[str, ...])
    for relation in topo.get_part_of_relations(ids[0]):
        assert_type(relation.mouth_id, str | None)
        for incidence in relation.portals:
            assert_type(incidence.side, Literal['negative', 'positive'])
            assert_type(incidence.area_interval_nm2, tuple[float, float])
    chain = topo.get_feature_axial_capacity('CHA-1', include_chamber_chain=True)[
        'chamber_chain'
    ]
    assert_type(chain['partition_key'], str | None)
    for room in chain['rooms']:
        assert_type(room['portal_sides'], dict[int, Literal['negative', 'positive']])
        assert_type(room['mouth_ids'], list[str | None])
        assert_type(room['regions'], dict[int, tuple[Any, Any]])
    for portal in chain['portals']:
        assert_type(portal['part_ids'], list[int])
        assert_type(portal['area_interval'], tuple[Any, Any])
    mapping: Mapping[str, BaseFeature] = topo
    assert_type(mapping['POC-1'], BaseFeature)
    assert_type(topo['POC-1'], BaseFeature)
    assert_type(iter(topo), Iterator[str])
    assert_type(topo.copy(), Topography)
    assert_type(topo.features, Mapping[str, BaseFeature])

    assert_type(topo.get_features(), set[BaseFeature])
    assert_type(topo.get_features(by='id', value=['POC-1']), set[BaseFeature])
    assert_type(topo.get_features(by='type', value='void'), set[BaseFeature])
    assert_type(topo.get_features(by='dimensionality', value=2), set[BaseFeature])
    assert_type(topo.get_features(as_feature_ids=True), set[str])
    assert_type(topo.get_features(grouped_by='type'), dict[str | int, set[BaseFeature]])
    assert_type(
        topo.get_features(grouped_by='dimensionality', as_feature_ids=True),
        dict[str | int, set[str]],
    )
    assert_type(
        topo.get_features(grouped_by=grouping, as_feature_ids=identifiers),
        set[BaseFeature]
        | set[str]
        | dict[str | int, set[BaseFeature]]
        | dict[str | int, set[str]],
    )

    counts = topo.info()
    assert_type(counts['total'], int)
    assert_type(counts['by_type'], dict[str, int])
    assert_type(counts['by_shape'], dict[ShapeType, int])
    assert_type(counts['by_dimensionality'], dict[int, int])
    assert_type(counts['by_dimensionality'].get(2, 0), int)

    profile = topo.get_channel_mouth_profile('CHA-1')
    assert_type(profile['mouths'], dict[str, int])
    passage = profile['regions'][0]['mouths']['MOU-1']
    assert_type(passage['distance_hops'], int)
    assert_type(passage['first_exit_probability'], float)

    contacts = topo.get_feature_face_contacts('POC-1')
    beaches = topo.get_feature_local_beaches('POC-1', piece_id=7, region_id=0)
    assert_type(beaches['shores'][7]['wet_atom_indices'], list[int])
    assert_type(beaches['shores'][7]['regions'][0]['beach_nm'], list[str])
    reach = topo.get_feature_shore_reach('POC-1', piece_id=7)
    assert_type(reach['sources'][0]['tetrahedron_id'], int)
    remote = reach['shores'][7]['remote']
    if remote is not None and remote['status'] == 'reached':
        assert_type(remote['region_id'], int)
    covered = topo.get_feature_shore_areas('POC-1', piece_id=7)
    assert_type(covered['local_region_ids'], list[int])
    assert_type(covered['union']['interval'], tuple[Any, Any])
    shores = topo.get_feature_shore_coverage('POC-1', refine_depth=17)
    assert_type(shores['refined'], list[int])
    assert_type(shores['undecided'], list[int])
    assert_type(shores['remote_only']['interval'], tuple[Any, Any])
    assert_type(shores['shores'][7]['wet_tetrahedron_id'], int)
    sweep = topo.get_feature_dry_sweep('POC-1', tetrahedron_id=4)
    assert_type(sweep['atom_indices'], list[int])
    assert_type(sweep['union']['interval'], tuple[Any, Any])
    assert_type(sweep['shores'][7]['wet_tetrahedron_id'], int)
    past = topo.get_feature_past_beach_volume('POC-1')
    assert_type(past['cells'][4]['shore_ids'], list[int])
    assert_type(past['union']['interval'], tuple[Any, Any])
    assert_type(past['refinements'], list[tuple[int, int]])
    bodies = topo.get_swept_volume(['POC-1', 'POC-2'])
    assert_type(bodies['wet']['overlap']['interval'], tuple[Any, Any])
    assert_type(bodies['owners']['POC-1']['sources'][0]['tetrahedron_id'], int)
    assert_type(
        bodies['cells'][0]['by_feature']['POC-1']['exclusive']['interval'],
        tuple[Any, Any],
    )
    volume = topo.get_feature_center_volume('POC-1')
    balance = topo.get_center_volume_balance()
    assert_type(balance['min_size'], int)
    assert_type(balance['components'][1]['feature_id'], str | None)
    assert_type(balance['components'][1]['opening_ids'], list[int])
    assert_type(volume['regions'][0]['atom_indices'], list[int])
    assert_type(volume['regions'][0]['witness_nm'], list[str])
    center = topo.get_feature_center_volume('POC-1', include_centroid=True)['centroid']
    assert_type(center['component_id'], int | None)
    assert_type(center['witness_region_id'], int)
    areas = topo.get_feature_opening_areas('POC-1')
    assert_type(areas['openings'][1]['mouth_id'], str | None)
    assert_type(areas['patches'][0]['region_id'], int)
    assert_type(areas['patches'][0]['witness_nm'], list[str])
    walls = topo.get_feature_wall_areas('POC-1')
    assert_type(walls['atoms'][1]['region_ids'], list[int])
    assert_type(walls['regions'][0]['atom_indices'], list[int])
    assert_type(walls['regions'][0]['witness_nm'], list[str])
    wall_profile = topo.get_feature_wall_profile('POC-1')
    assert_type(wall_profile.wall_atom_indices, tuple[int, ...])
    chemical = wall_profile.hydrophobic_composition()
    assert_type(chemical['chemical_graph_key'], str)
    assert_type(chemical['selected_atom_indices'], tuple[int, ...])
    traversal = topo.get_feature_route_profile('CHA-1', None, objective='axis')
    assert_type(traversal.feature_id, str)
    assert_type(traversal.spans[0]['atom_indices'], tuple[int, ...])
    assert_type(traversal.stations[0]['arc_interval'], tuple[Any, Any])
    annotated = traversal.composition({4: 'ring'}, label_source='marker')
    assert_type(annotated['labels']['ring']['fraction_of_known']['value'], float | None)
    assert_type(traversal.hydrophobic_composition()['chemical_graph_key'], str)
    patches = topo.get_feature_wall_patches('POC-1', [1, 2])
    assert_type(patches['pieces'][0]['atom_index'], int)
    assert_type(patches['patches'][0]['atom_indices'], tuple[int, ...])
    evaluation = topo.evaluate_feature_pose(
        'POC-1', None, None, pose_id='A', cutoff=None
    )
    assert_type(evaluation['contacts']['pairs'], tuple[tuple[int, int], ...])
    occ = evaluation['occupancy']
    if occ['status'] == 'computed':
        assert_type(occ['tetrahedron_ids'], tuple[int, ...])
        assert_type(occ['clipped_tetrahedron_ids'], tuple[int, ...])
    poses = topo.get_feature_pose_evaluator('CHM-1', allow_shared_carriers=False)
    assert_type(poses.source_id, str)
    pose = poses.evaluate(None, None, pose_id='A', cutoff=None)
    assert_type(pose['allow_shared_carriers'], bool)
    pose_reach = topo.evaluate_pose_reach(['POC-1', 'POC-2'], None, None, pose_id='A')
    assert_type(pose_reach['owner_sets_complete'], bool)
    assert_type(pose_reach['component_keys']['POC-1'], str)
    assert_type(
        pose_reach['by_owner_set'][()]['status'],
        Literal['bounded', 'exact', 'unresolved'],
    )
    composition = wall_profile.composition({4: 'A', 5: None}, label_source='test')
    assert_type(composition['labels']['A']['atom_indices'], tuple[int, ...])
    assert_type(composition['coverage']['wall']['value'], float | None)
    assert_type(composition['atoms'][4]['label'], str | None)
    assert_type(
        composition['labels']['A']['possible_fraction']['contact'],
        tuple[float, float] | None,
    )
    roles = topo.get_feature_atom_contacts('POC-1')
    if 'part_of' in roles:
        assert_type(roles['part_of'].child_id, str)
    if 'part_of' in walls:
        assert_type(walls['part_of'].parent_id, str)
    assert_type(roles['support_atom_indices'], list[int])
    assert_type(roles['atoms'][1]['dimension'], int | None)
    assert_type(roles['regions'][0]['atoms'][1]['limit_nm'], list[str] | None)
    assert_type(contacts['cells'][0]['region_ids'], list[int])
    assert_type(contacts['pieces'][0]['polygon_nm'], list[list[str]])
    assert_type(contacts['pieces'][0]['passages'][0]['mouth_id'], str | None)
    depth = topo.get_feature_depth_profile('POC-1')
    pair = topo.get_point_passage(object(), object(), blocked_patch_ids=[2])
    assert_type(pair['start']['feature_id'], str | None)
    if pair['route'] is not None:
        assert_type(pair['route']['crossings'][0]['seam_id'], int | None)
        assert_type(pair['route']['region_ids'], list[int])
    crossing = topo.get_boundary_passage(range(7), range(35, 42))
    assert_type(crossing['sides'][0][0]['patch_id'], int)
    assert_type(crossing['components'][1]['other_opening_ids'], list[int])
    assert_type(crossing['components'][1]['openings'][1]['mouth_id'], str | None)
    access = topo.get_probe_access_profile(position=object(), probe_radii=None)
    assert_type(access['samples'][0]['feature_id'], str | None)
    assert_type(access['samples'][0]['patch_ids'], list[int])
    assert_type(depth['openings'][1]['mouth_id'], str | None)
    assert_type(depth['regions'][0]['depth_hops'], int | None)
    assert_type(depth['deepest_region_ids'], list[int])

    discovery = topo.discover_dry_reliefs(axis='z')
    assert_type(discovery, DryReliefDiscovery)
    assert_type(
        discovery.compare_candidates(topo.discover_dry_reliefs(axis='x')),
        DryReliefDirectionComparison,
    )
    relief = topo.evaluate_dry_relief((14, 15), axis='z', hypotheses=((14,), (15,)))
    assert_type(relief, DryReliefAssessment)
    assert_type(relief.volume_nm3, Fraction | None)
    assert_type(relief.compare_extent(relief), DryReliefComparison)
    relief_id = topo.register_dry_relief((14, 15), axis='z')
    assert_type(relief_id, str)
    assert_type(topo.get_feature_dry_relief(relief_id), DryReliefAssessment)
    assert_type(topo.get_interface_realization('INT-1'), InterfaceRealization)
    assert_type(
        topo.get_feature_interface_patch('INT-1').get_footprint_topology(),
        ProjectedFootprintTopology | None,
    )
    assert_type(
        topo.get_feature_interface_patch('INT-1').get_footprint_boundaries(),
        ProjectedFootprintBoundaries | None,
    )
    assert_type(
        topo.get_interface_realizations('declared'), tuple[InterfaceRealization, ...]
    )
