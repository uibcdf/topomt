from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.fixed_course_extent import oblique_fixture, physical_courses
from devtools.reference_validator.verify.geometry import segment_is_free

CASE = (
    Path(__file__).resolve().parents[2]
    / 'docs/content/benchlab/synthetic/tapered_oblique_trench'
)
RECEIPTS = {
    'right_angle': '2d3a15c77afba4bdd6153020b8275499f4696b265dcf938db00f0ef0c4b8cc02',
    'oblique': '46e9b9e3568ae9d2f19dbffbba75a9c8daabd28ca0d30a4060acaa2406b6dc18',
}


def test_held_out_trench_has_an_oblique_clear_route_and_a_blocked_chord():
    model = oblique_fixture()
    paths, connector = physical_courses('oblique')
    assert paths['cleft'][0][1] == paths['cleft'][1][1]
    a, b = paths['groove']
    assert b[1] - a[1] == 4 * (b[0] - a[0]) > 0
    path = [*paths['cleft'], *connector[1:-1], *paths['groove']]
    assert all(segment_is_free(model, a, b) for a, b in pairwise(path))
    assert not segment_is_free(model, path[0], path[-1])
    assert model.probe == F(1, 8)


def test_declared_sections_retain_both_reference_cores_after_subdivision():
    for name, digest in RECEIPTS.items():
        data = _read(CASE / f'{name}_v1.json.gz', digest)
        coarse, refined = data['volumes']['coarse'], data['volumes']['refined']
        assert len(data['planes']['coarse']) == 4
        assert len(data['planes']['refined']) == 6
        assert len(data['owners']) == 5
        assert sum(len(v) for v in data['owners'].values()) == 7
        for key, value in coarse.items():
            a, b = map(F, value)
            c, d = map(F, refined[key])
            assert 0 < max(a, c) <= min(b, d)
        for layout, checks in data['core_checks'].items():
            assert {k: v['fraction'] for k, v in checks.items()} == {
                'cleft': '1',
                'groove': '1',
            }
            groups = data['remainder'][layout]
            anchors = groups['witnesses']
            assert set(anchors) == {'narrow_end', 'turn', 'wide_end'}
            assert len(groups['groups']) == 3
            assert {i for ids in anchors.values() for i in ids} == {0, 1, 2}
        for label, rows in data['fixed_sections'].items():
            assert len(rows) == 3
            assert set(data['assignments'][label]) == set.intersection(
                *(set(map(int, row['part_witnesses_nm'])) for row in rows)
            )


def test_original_pocket_readback_carries_observation_volumes_and_remainder():
    for name, digest in RECEIPTS.items():
        data = _read(CASE / f'{name}_v1.json.gz', digest)
        readback = data['readback']
        assert readback['parent_type'] == 'pocket'
        assert readback['summary'] == 'mixed'
        assert readback['roundtrip_preserved'] and readback['rename_preserved']
        assert readback['parent_support']['kind'] == 'probe_center_region'
        assert readback['mouth_support']['kind'] == 'probe_center_opening'
        narrow, wide, unresolved = readback['observations']
        coarse = data['volumes']['coarse']
        assert narrow['shape'] == 'cleft_candidate'
        assert narrow['attributed_volume_nm3'] == coarse['cleft_only']
        assert wide['shape'] == 'groove_candidate'
        assert wide['attributed_volume_nm3'] == coarse['groove_only']
        assert unresolved['shape'] is None and unresolved['state'] == 'unresolved'
        assert unresolved['unassigned_parent_volume_nm3'] == coarse['outside']
