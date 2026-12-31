"""Independent controls for the three reserved concavities and the open trench."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab import depression_sections as ref
from devtools.reference_validator.model import Atom, Box, Model, point


def _model(centers, size=F(1, 4)):
    return Model(
        tuple(Atom(i, point(p), size) for i, p in enumerate(centers)),
        F(0),
        Box(point((-1, -1, -1)), point((1, 1, 1))),
        '0' * 64,
    )


def test_supporting_triangle_beats_the_bounding_box_in_both_directions():
    tetra = _model([(-1, -1, 0), (1, -1, 0), (0, 1, 0), (0, 0, 1)])
    hull = ref.Sections(tetra)
    assert hull.ends(point((0, F(1, 4), 0)), 2) == (0, F(3, 4))
    assert hull.ends(point((0, 0, F(1, 2))), 0) == (F(-1, 4), F(1, 4))
    with pytest.raises(ValueError):
        hull.ends(point((1, 1, 0)), 2)
    with pytest.raises(ValueError):
        ref.Sections(replace(tetra, atoms=tetra.atoms[:3]))


def test_free_exit_is_distinct_from_contact_on_a_hull_plane():
    centers = list(product((-1, 1), repeat=3))
    free = ref.measure(_model(centers))
    assert free['entry']['kind'] == 'hull'
    assert free['entry']['distance_nm'] == ['2', '2']
    assert all(row['x']['kind'] == 'open' for row in free['slices'])
    touch = ref.measure(_model([*centers, (0, F(1, 4), 1)]))
    assert touch['entry']['kind'] == 'excluded'
    assert not touch['slices']


def test_ties_identify_every_first_contact_and_do_not_block_the_free_interval():
    centers = [*product((-1, 1), repeat=3), (F(1, 4), 0, 0), (-F(1, 4), 0, 0)]
    result = ref.measure(_model(centers))
    assert result['entry']['atoms'] == [8, 9]
    assert result['entry']['distance_nm'] == ['1', '1']
    assert len(result['slices']) == 3


def test_source_profile_must_match_ordered_input_before_calculation(tmp_path):
    path = tmp_path / 'surface_funnel.pdb'
    path.write_text('END\n')
    with pytest.raises(ValueError, match='digest'):
        ref.models(path, '0' * 64)


def test_funnel_three_decreasing_widths_do_not_prove_monotonic_taper():
    for model in ref.source_models('surface_funnel'):
        result = ref.measure(model)
        assert result['entry']['atoms'] == [278]
        assert float(F(result['entry']['distance_nm'][0])) == pytest.approx(0.712)
        for axis in 'xy':
            intervals = [tuple(map(F, r[axis]['width_nm'])) for r in result['slices']]
            assert (
                intervals[0][0] > intervals[1][1] and intervals[1][0] > intervals[2][1]
            )
            wider = result['reversals'][axis]
            assert wider['quarter'] == 3
            assert F(wider['span']['width_nm'][0]) > intervals[2][1]


def test_received_check_rejects_different_first_wall():
    decimal, received = ref.source_models('surface_funnel')
    a, b = ref.measure(decimal), ref.measure(received)
    ref.compare(a, b)
    b['entry']['atoms'] = [0]
    with pytest.raises(ArithmeticError, match='contact'):
        ref.compare(a, b)


def test_cover_above_probe_uses_all_centers_even_for_a_nonbox_hull():
    from devtools.benchlab.escape_cover import center_escape_cover

    tetra = _model([(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)])
    assert center_escape_cover(tetra, budget=65)['status'] == 'unresolved'
    assert center_escape_cover(replace(tetra, probe=F(2)))['status'] == 'no_trapping'
    with pytest.raises(ValueError, match='dimension'):
        center_escape_cover(replace(tetra, atoms=tetra.atoms[:3]))


def test_residual_boxes_need_an_enclosing_nearest_set_and_a_complete_search():
    from devtools.benchlab.depression_maxima import maxima

    tetra = _model([(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)])
    result = maxima(tetra, budget=1)
    assert result['status'] == 'witnessed'
    (peak,) = result['maxima']
    assert peak['point_nm'] == ['0'] * 3
    assert F(peak['inradius2_nm2']) == F(1, 3)
    assert F(peak['nearest2_nm2']) == 3
    assert maxima(tetra, budget=1, limit=0)['status'] == 'unresolved'
    right = _model([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)])
    assert maxima(right, budget=1)['status'] == 'no_trapping'


def test_cospherical_cube_has_one_peak_with_eight_sites():
    from devtools.benchlab.depression_maxima import maxima

    cube = _model(list(product((-1, 1), repeat=3)))
    result = maxima(cube, budget=1)
    assert result['status'] == 'witnessed'
    (peak,) = result['maxima']
    assert peak['sites'] == list(range(8))
    assert F(peak['inradius2_nm2']) == 1


def test_dry_audit_rejects_double_ownership_and_missing_face():
    from devtools.benchlab.depression_replay import dry_check

    cells = [
        dict(
            tetrahedron_id=i,
            atom_indices=[0, 1, 2, i + 3],
            rule='power_bound',
            region_ids=[],
        )
        for i in range(2)
    ]
    row = dict(
        tetrahedron_indices=[0, 1],
        tetrahedron_support=[[0, 1, 2, 3], [0, 1, 2, 4]],
        dry_edges=[dict(source_tetrahedron_id=0, target_tetrahedron_id=1)],
    )
    assert dry_check(cells, [row])['edges'] == 1
    with pytest.raises(ArithmeticError, match='ownership'):
        dry_check(cells, [row, row])
    with pytest.raises(ArithmeticError, match='face'):
        dry_check(cells, [dict(row, dry_edges=[])])


def test_funnel_no_trapping_is_separate_from_the_registered_one_mouth_family():
    from devtools.benchlab.depression_replay import read

    row = read('surface_funnel')
    for name in ('decimal', 'received'):
        assert row[name]['escape']['status'] == 'no_trapping'
        assert row[name]['escape']['cover']['unresolved'] > 0
    assert row['result']['families'] == {'pocket': 1, 'mouth': 1}
    assert row['result']['path']['feature_type'] == 'pocket'
    assert len(row['result']['roles']['wall_atom_indices']) == 33


def test_slab_cover_must_check_every_box_including_a_hole_between_the_sites():
    from devtools.benchlab.nested_well import covered_below

    corners = list(product((-1, 1), repeat=3))
    assert covered_below(_model(corners, F(2)), F(0))['status'] == 'covered'
    hole = covered_below(_model(corners, F(1)), F(0))
    assert hole['status'] == 'unresolved'
    assert (
        covered_below(_model(corners, F(2)), F(0), budget=1)['status'] == 'unresolved'
    )
    with pytest.raises(ValueError):
        covered_below(_model(corners), F(3))


def test_smaller_probe_has_a_verified_route_below_the_bowl_floor():
    import json

    from devtools.benchlab.nested_well import controls
    from devtools.benchlab.synthetic_inventory import STUDIES

    case = 'pathological_pocket_in_pocket'
    data = json.loads((STUDIES / case / 'smaller_probe_v1.json').read_text())
    assert data['local_regions'] == 107
    assert [r['height_nm'] for r in data['cuts']] == ['1', '9/10']
    for cut in data['cuts']:
        assert cut['status'] == 'separating' and cut['portals'] == 1
        assert cut['openings'] == {'negative': [], 'positive': [1]}
    for key, model in zip(
        ('decimal', 'received'), ref.source_models(case), strict=True
    ):
        row = controls(model)
        assert row == data[key]
        assert row['lower']['status'] == 'covered'
        assert F(row['station_nm'][-1]) == F('0.6')
        assert F(row['clearance_power_nm2']) > 0
        assert F(row['between_cuts_nm3']) == F('0.000008')


def test_cube_between_cuts_requires_both_inclusion_and_clearance():
    from devtools.benchlab.nested_well import free_cube

    cube = _model(list(product((-1, 1), repeat=3)))
    assert free_cube(cube, point((0, 0, 0)), F(1, 4)) == F(1, 8)
    with pytest.raises(ValueError, match='hull'):
        free_cube(cube, point((0, 0, F(3, 4))), F(1, 4))
    with pytest.raises(ValueError, match='contact'):
        free_cube(replace(cube, probe=F('1.1')), point((0, 0, 0)), F(1, 4))


@pytest.mark.parametrize(
    'case,regions,dry,support,wall,extra',
    [
        ('surface_groove', 64, 675, 41, 60, 19),
        ('surface_funnel', 25, 2149, 19, 33, 14),
        ('surface_cleft', 56, 7146, 36, 105, 69),
        ('pathological_pocket_in_pocket', 64, 2748, 37, 52, 21),
    ],
)
def test_source_bound_controls(case, regions, dry, support, wall, extra):
    from devtools.benchlab.depression_replay import read

    receipt = read(case)
    for key in ('decimal', 'received'):
        assert receipt[key]['escape']['status'] == 'no_trapping'
    out = receipt['result']
    assert out['local_regions'] == regions
    assert out['dry']['cells'] == dry
    assert out['families'] == {'pocket': 1, 'mouth': 1}
    roles = out['roles']
    a, b, c = (
        set(roles[k + '_atom_indices']) for k in ('support', 'wall', 'contactable')
    )
    assert b == c and set(out['first_contacts']) <= c
    assert (len(a), len(b), len(b - a)) == (support, wall, extra)


def test_apparent_cleft_and_funnel_have_equal_axial_spans_but_trench_is_elongated():
    from devtools.benchlab.depression_replay import read

    for case in ('surface_cleft', 'surface_funnel', 'surface_groove'):
        row = read(case)
        for key in ('decimal', 'received'):
            mid = row[key]['slices'][1]
            x, y = [list(map(F, mid[axis]['width_nm'])) for axis in 'xy']
            if case == 'surface_groove':
                assert x[0] > 6 * y[1]
            else:
                assert x == y
