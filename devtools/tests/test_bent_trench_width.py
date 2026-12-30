from fractions import Fraction as F

from devtools.benchlab import bent_trench_width as trench
from devtools.benchlab.asymmetric_chamber import _read


def test_independent_geometry_requires_detour_and_supports_two_local_shapes():
    evidence = trench.reference(trench.fixture())
    assert evidence['paths'] == {'elbow': True, 'chord': False}
    narrow, wide = evidence['strips'].values()
    assert F(narrow['width_nm'][1]) < F(narrow['depth_nm'][0])
    assert F(wide['width_nm'][0]) > F(wide['depth_nm'][1])
    assert [row['shape'] for row in (narrow, wide)] == [
        'cleft_candidate',
        'groove_candidate',
    ]
    assert all(F(row['length_nm']) > F(row['width_nm'][1]) for row in (narrow, wide))


def test_frozen_course_keeps_local_runs_and_both_exits_on_one_parent():
    directory = trench.ROOT / 'docs/content/benchlab/synthetic/bent_trench_width'
    record = _read(
        directory / 'course_v1.json.gz',
        '01217ef1bbb6271875cb7c0fc29efdddd125403bea16d1f0bf6a44c132e223b0',
    )
    assert record['reference'] == trench.reference(trench.fixture())
    reader = record['readback']
    assert reader['parent_type'] == 'pocket'
    assert reader['summary'] == 'mixed'
    assert reader['roundtrip_preserved'] and reader['rename_preserved']
    assert record['routes']['parent'] == reader['parent_id']
    assert record['routes']['opening']['mouth_id'] == reader['mouth_id']
    for name in ('horizontal_exit', 'vertical_exit'):
        route = reader['routes'][name]
        assert route['endpoint_opening_ids'] == [[], [reader['opening']]]
        assert route['clearance_atom_indices']
    for scale in ('1', '2', '4'):
        intervals = [
            (row['location']['span_indices'], row['shape'])
            for row in reader['observations']
            if row['window_each_side_in_probe_radii'] == scale
        ]
        assert intervals == [
            ([0, 12], 'cleft_candidate'),
            ([12, 15], None),
            ([15, 34], 'groove_candidate'),
            ([34, 36], None),
        ]
