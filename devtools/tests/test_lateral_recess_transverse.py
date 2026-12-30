from fractions import Fraction as F

from devtools.benchlab import lateral_recess_transverse as trial
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.lateral_reference import positions
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.reference_validator.verify.geometry import point_is_free


def test_clear_course_prism_and_blocked_neck_use_same_centers():
    prism = trial.course_prism()
    for probe in PROBES[:3]:
        model = fixture('lateral', probe)
        assert trial.prism_margin(model) > 0
        assert point_is_free(model, positions()['recess'])
        assert point_is_free(model, positions()['neck']) == (probe < F(1, 8))
    assert prism.lower[0] == F(-1, 2) and prism.upper[0] == F(1, 2)


REPLAYS = {
    12: '1bc9d2cbb6ab96078c7cdbbd2efc6f2f63e7a02cddc16dc2a09923abb31fb0e6',
    14: '6dc2fcdc6dc64d06cb84ef73d9a2886020a9c8238772bb5d6bbb7b16dadca502',
    16: 'a65da412b30fecf65a5290935ba0e22de05f17acab6337b25b3bdb4353e1c365',
}


def _readback(n: int) -> dict:
    return _read(trial.lateral.CASE / f'lateral_{n}_transverse_v1.json.gz', REPLAYS[n])


def test_both_open_probes_need_the_neck_to_distinguish_the_recess():
    for n in (12, 14):
        r = _readback(n)
        assert r['profile']['summary'] == 'groove_candidate'
        distal = trial.lateral.read(F(n, 128))['slices']['neck']['distal']
        assert r['neck']['shared_wall_atom_ids'] == [96, 117, 118, 139]
        volumes = []
        for name in ('three', 'four'):
            uncut = r['layouts']['course_planes']['samples'][name]['rules']['every']
            comparison = r['layouts']['with_neck']['samples'][name]['rules']
            assert uncut['includes_recess_witness']
            assert comparison['any']['includes_recess_witness'] == (name == 'three')
            assert not comparison['every']['includes_recess_witness']
            assert comparison['every']['course_prism']['fraction'] == '1'
            assert comparison['every']['regions']['overlap'] == ['0', '0']
            assert trial.coverage._checked(
                trial.coverage._parse_bounds(
                    comparison['every']['regions']['recess_only']
                ),
                distal['volume_nm3'],
            )
            parts = comparison['every']['regions'].values()
            reconstructed = tuple(sum(F(p[i]) for p in parts) for i in (0, 1))
            lo, hi = trial.coverage._parse_bounds(
                trial.lateral.read(F(n, 128))['full']['volume_nm3']
            )
            assert max(reconstructed[0], lo) <= min(reconstructed[1], hi)
            volumes.append(comparison['every']['regions']['course_only'])
        assert volumes[0] == volumes[1]


def test_closed_recess_readback_keeps_a_distinct_void_and_shared_wall_sources():
    r = _readback(16)
    public = r['public_readback']
    positions_after = public['positions']
    assert positions_after['neck']['fit'] == 'contact'
    assert r['neck']['status'] == 'unavailable'
    assert r['routes']['approach']['reason'] == 'blocked_route'
    course, recess = (
        positions_after[name]['feature_id'] for name in ('middle', 'recess')
    )
    assert public['families'][course] == 'pocket'
    assert public['families'][recess] == 'void'
    assert positions_after['recess']['access'] == 'enclosed'
    walls = {v['feature_id']: v['wall_atom_area_nm2'] for v in public['roots'].values()}
    assert set(walls[course]) & set(walls[recess]) == {'96', '117', '118', '139'}
    assert (
        sum(v['kind'] == 'probe_center_opening' for v in public['bindings'].values())
        == 1
    )
