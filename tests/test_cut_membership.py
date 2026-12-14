"""Check full chamber alternatives, attachments and conservative volume accounting."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import cut_membership as study
from devtools.reference_validator.verify._interval import _exact

ARCHIVE = 'c9a0b8b25d57e78f8253b1cd9182fda41006da6a2aea7f9c177211793c8adb14'


def _frozen():
    record = study._read(study.CASE / 'cut_membership_v1.json.gz', ARCHIVE)
    assert record['protocol_sha256'] == study.PROTOCOL
    assert record['support_sha256'] == study.SUPPORT
    return record['cases']


def test_two_incompatible_partitions_do_not_create_a_third():
    volumes = {k: _exact(v) for k, v in zip('cenw', (10, 1, 2, 4), strict=True)}
    cuts = {
        'east': {'chamber': ['c', 'e'], 'arm': ['w', 'n']},
        'north': {'chamber': ['c', 'n'], 'arm': ['w', 'e']},
    }
    result = study.summarize(volumes, cuts)
    chamber = result['owners']['chamber']
    assert chamber['fixed']['clips'] == ['c']
    assert chamber['possible']['clips'] == ['c', 'e', 'n']
    assert chamber['variable']['nm3'] == ['3', '3']
    assert chamber['fixed']['attained_by'] == chamber['possible']['attained_by'] == []
    assert chamber['range_nm3'] == ['11', '12']
    assert result['owners']['arm']['fixed']['clips'] == ['w']
    assert result['cuts']['east']['chamber']['clips'] == ['c', 'e']
    assert result['cuts']['north']['arm']['nm3'] == ['5', '5']


@pytest.mark.parametrize('wrong', [[], ['w', 'e'], ['w', 'w'], ['x']])
def test_no_missing_duplicated_or_substituted_clips(wrong):
    with pytest.raises(ValueError, match='partition'):
        study.summarize(
            {'w': _exact(1), 'e': _exact(2)}, {'only': {'west': wrong, 'east': ['e']}}
        )


def test_no_empty_family_and_no_owner_changes():
    with pytest.raises(ValueError):
        study.summarize({'c': _exact(2)}, {})
    with pytest.raises(ValueError):
        study.summarize({'c': _exact(2)}, {'a': {'x': ['c']}, 'b': {'y': ['c']}})


@pytest.mark.parametrize('variant,qualified', [('wide', 2), ('tight', 4)])
def test_replay_chamber_choices_and_reject_a_swapped_exit(variant, qualified):
    source = study.inputs(variant)
    graph = source['partition']
    names, boxes = study.clips(graph)
    families = study.alternatives(source, names)
    assert len(names) == len(boxes) == 9
    assert len(families['all']) == 12
    assert len(families['four']) == 4
    assert len(families['qualified']) == qualified
    for row in families['all'].values():
        assert 'center' in row['chamber']
        for arm in study.DIRECTIONS:
            assert names[graph['anchors'][arm + '_mouth']] in row[arm]
    anchors = graph['anchors']
    anchors['east_mouth'], anchors['north_mouth'] = (
        anchors['north_mouth'],
        anchors['east_mouth'],
    )
    with pytest.raises(ValueError, match='attachment'):
        study.alternatives(source, names)


def test_tube_one_prescribed_cut_has_no_variable_space():
    result = study.measure('tube')
    archived = _frozen()['tube']
    for key in ('families', 'clips', 'meshes', 'hull'):
        assert result[key] == archived[key]
    assert result['scientific_attribution']['references']
    for owner in result['families']['single']['owners'].values():
        assert owner['variable']['nm3'] == ['0', '0']
        assert owner['possible'] == owner['fixed']
        assert F(owner['range_nm3'][0]) > 0
    assert (
        result['meshes']['original']['members']['left']
        != result['meshes']['original']['members']['right']
    )


def test_reject_a_cut_through_a_wet_carrier():
    source = study.inputs('tube')
    graph = source['partition']
    graph['axes_nm'][0][1] = '1/32'
    _, boxes = study.clips(graph)
    model = study.reference_model(55 / 256)
    native = study.native_data(model, backend='python').dfn.region_graph
    with pytest.raises(ValueError, match='explicit clipping'):
        study._contraction(model, native, graph, boxes)


@pytest.mark.parametrize('variant', ['wide', 'tight'])
def test_rebuild_families_and_intersect_native_bounds_across_meshes(variant):
    case = _frozen()[variant]
    source = study.inputs(variant)
    names, boxes = study.clips(source['partition'])
    assert case['source_sha256'] == study.SOURCES[variant]
    assert case['scientific_attribution']['references']
    volumes = {
        k: study._interval(row['volume_nm3']) for k, row in case['clips'].items()
    }
    assert study.agree(
        study._sum(volumes.values()), study._interval(case['hull']['volume_nm3'])
    )
    assert all(v.upper - v.lower <= F(1, 10**9) for v in volumes.values())
    for name, cuts in study.alternatives(source, names).items():
        family = case['families'][name]
        assert study.summarize(volumes, cuts) == family
        chamber = family['owners']['chamber']
        assert chamber['fixed']['attained_by'] and chamber['possible']['attained_by']
        for row in family['cuts'].values():
            total = study._sum(study._interval(group['nm3']) for group in row.values())
            assert study.agree(total, study._interval(case['hull']['volume_nm3']))
    four = case['families']['four']
    assert four['owners']['chamber']['variable']['clips'] == ['east_1', 'north_1']
    assert four['owners']['chamber']['fixed']['clips'] == ['center']
    assert case['families']['qualified']['owners']['chamber']['variable']['clips'] == (
        ['east_1'] if variant == 'wide' else ['east_1', 'north_1']
    )
    assert len(case['meshes']) == (5 if variant == 'tight' else 1)
    for name, row in case['meshes'].items():
        if variant == 'tight':
            model, graph, walk = study.branch_support.receive(name)
            assert walk['open_result_key'] == row['key']
        else:
            model = study.reserve()
            graph = study.native_data(model, backend='python').dfn.region_graph
        members, mouths = study._contraction(model, graph, source['partition'], boxes)
        assert row['members'] == members and row['mouths'] == mouths
        assert row['model_sha256'] == model.digest
        assert len(mouths) == 4
    for clip, proof in volumes.items():
        bounds = [proof]
        for mesh in case['meshes'].values():
            ids = mesh['members'][clip]
            total = study._sum(study._interval(mesh['nodes_nm3'][str(i)]) for i in ids)
            bounds.extend([total, study._interval(mesh['clips_nm3'][clip])])
        assert max(v.lower for v in bounds) <= min(v.upper for v in bounds)
