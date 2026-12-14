"""Check spatial shape measurements against their frozen supports."""

from fractions import Fraction as F

from devtools.benchlab import shape_study as study


def test_archived_centers_keep_membership_separate_from_connectivity():
    profiles = study.run('paired')['results']
    frozen = _saved('paired')
    assert profiles['sources'] == frozen['sources']
    for case in ('gates', 'narrow_interval', 'throat_first'):
        for step, sections in profiles[case].items():
            for name, row in sections.items():
                prior = frozen[case][step][name]
                for field in ('key', 'location', 'witnesses'):
                    assert row[field] == prior[field]
                study.agree([row['shape'], prior['shape']])
    for stage in ('open', 'closed'):
        row = profiles['gates'][stage]
        assert row['whole']['location']['status'] == 'blocked'
        assert [row[s]['location']['status'] for s in ('left', 'right')] == [
            'free',
            'free',
        ]
        for v in row['whole']['shape']['center_nm']:
            assert F(v[0]) <= 0 <= F(v[1])
        left, right = [row[s]['location']['component'] for s in ('left', 'right')]
        assert (left == right) == (stage == 'open')
    for name in ('narrow_interval', 'throat_first'):
        for stage in ('start', 'lower', 'upper'):
            for row in profiles[name][stage].values():
                assert list(map(bool, row['shape']['axes'])) == [True, False, False]
                assert F(row['shape']['ratio'][0]) > 1
    assert profiles['scientific_attribution']['references']


def test_shared_center_reintegrates_on_the_unchanged_primary_mesh():
    from devtools.benchlab import chamber_shape as chambers

    source = chambers.source_for('tight')
    row = chambers.collect('tight', 'original', source, {}, only='center')
    assert len(row['groups']['center']['members']) in range(19, 25)
    v = F(row['groups']['center']['moments'][0][0])
    assert F('0.019482705') < v < F('0.019482707')
    assert row['key'] == source['meshes']['original']['key']


def test_empty_flattened_void_has_no_shape_or_witness():
    from devtools.benchlab import cavity_shape as cavity

    profile = cavity.profile_at('oblate_void', 2.2)
    assert profile['components'] == {}
    assert profile['union'] is None
    assert profile['key']
    assert profile['model_sha256']


ARCHIVES = {
    'paired': (
        'separated_gates',
        '112503b4ea5474ce38d50be868120fd3feb3248aade410d0bed34811dc7cf212',
    ),
    'tight': (
        'chamber_with_staggered_arm_closures',
        '7a2fe2636232e37310bb20642e5a5d35d07459db0469a59cfac0dd86b0320d9e',
    ),
    'wide': (
        'chamber_with_staggered_arm_closures',
        '2dbfbc9c10d384eef5ac00819d5dbb712f9bc5366a46be5175166d6b8ad061a2',
    ),
    'oblate_void': (
        'oblate_void',
        '85ccb43b32d1d4658f3ffaa641a10db13368723f3f0ce5a2376579e32c48abcb',
    ),
}


def _saved(name):
    from devtools.benchlab.catalog_topology import STUDIES

    directory, digest = ARCHIVES[name]
    record = study._read(STUDIES / directory / f'shape_{name}_v1.json.gz', digest)
    assert record['case'] == name and record['schema'] == 'topomt.benchlab.shape/1'
    assert record['protocol_sha256'] == study.PROTOCOL
    assert record['origin_nm'] == [0, 0, 0] and record['backend'] == 'python'
    assert record['results']['scientific_attribution']['references']
    return record['results']


def test_every_joint_window_recombines_on_the_frozen_meshes():
    from devtools.benchlab import chamber_shape as chambers

    for variant, expected_meshes, qualified in [('tight', 5, 4), ('wide', 1, 2)]:
        record = _saved(variant)
        assert record['source_sha256'] == chambers.SOURCE
        source = chambers.source_for(variant)
        assert record['families'] == chambers._families(source)
        assert {k: len(v) for k, v in record['families'].items()} == dict(
            four=4, all=12, qualified=qualified
        )
        meshes = record['meshes']
        assert len(meshes) == expected_meshes
        assert len(record['direct']) == 9
        load = study.inputs._load
        boxes = {}
        for label, raw in record['direct'].items():
            by_mesh = []
            for name, mesh in meshes.items():
                assert mesh['key'] == source['meshes'][name]['key']
                group = mesh['groups'][label]
                assert group['members'] == source['meshes'][name]['members'][label]
                by_mesh.append(load(group['moments']))
            boxes[label] = chambers.common(load(raw), *by_mesh)
            assert (
                record['witnesses'][label]['node']
                in meshes['original']['groups'][label]['members']
            )
        for tag, row in record['supports'].items():
            raw = chambers._sum(boxes[k] for k in tag.split('+'))
            assert raw == load(row['moments'])
            study.agree([row['shape'], study.shape_bounds.describe(raw)])
            assert set(row['baselines']) == set(meshes)
        for part in record['families']['all'].values():
            tags = list(part.values())
            assert sorted(x for tag in tags for x in tag.split('+')) == sorted(boxes)
            assert record['supports'][part['chamber']]['location']['status'] == 'free'


def test_flattened_void_centroids_and_union_are_distinct_questions():
    from devtools.benchlab import cavity_shape as cavity
    from devtools.benchlab import moment_flux as flux

    record = _saved('oblate_void')
    assert record['source_sha256'] == cavity.SOURCES['oblate_void']
    small = record['profiles']['1.4']
    assert small['counts']['public_families'] == {'void': 2}
    parts = list(small['components'].values())
    assert len(parts) == len({p['component'] for p in parts}) == 2
    for part in parts:
        assert part['location']['status'] == 'free'
        assert (
            part['location']['component']
            == part['component']
            == part['witness']['component']
        )
    whole = small['union']
    assert whole['location']['status'] == 'blocked'
    assert flux.add(
        *(study.inputs._load(p['moments']) for p in parts)
    ) == study.inputs._load(whole['moments'])
    for row in [*parts, whole]:
        study.agree(
            [
                row['shape'],
                study.shape_bounds.describe(study.inputs._load(row['moments'])),
            ]
        )
    assert record['profiles']['2.2']['union'] is None
