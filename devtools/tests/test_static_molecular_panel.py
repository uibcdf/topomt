"""Check local evidence used in the molecular comparison."""

import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import static_molecular_panel as panel
from devtools.reference_validator.model import Box, Model, point


def test_segment_clearance_checks_the_interior_and_strict_tangency():
    model = Model.from_spheres(
        [[0, 0, 0]],
        [F(1, 4)],
        F(1, 4),
        domain=Box(point([-2, -2, -2]), point([2, 2, 2])),
    )
    center = panel.clearance(model, [point([-1, 0, 0]), point([1, 0, 0])])
    assert center['fit'] == 'overlap'
    assert center['limit_A'][0] < -2.5 < center['limit_A'][1]
    grazing = panel.clearance(model, [point([-1, F(1, 2), 0]), point([1, F(1, 2), 0])])
    assert grazing['fit'] == 'tangent'
    assert grazing['limit_A'][0] < 2.5 < grazing['limit_A'][1]


def test_unequal_radii_can_make_the_farther_atom_limit_fit():
    model = Model.from_spheres(
        [[F(1, 2), 0, 0], [0, F(3, 4), 0]],
        [F(1, 8), F(1, 2)],
        F(1, 8),
        domain=Box(point([-1, -1, -1]), point([1, 1, 1])),
    )
    detail = panel.clearance(model, [point([0, 0, 0])])
    assert detail['fit'] == 'free'
    assert detail['limiting_candidates'] == [1]
    assert detail['limit_A'][0] < 2.5 < detail['limit_A'][1]


PANEL = {
    '1crn': ('db99338999c0ba8ba15d558ade8a7952691bf332eca088151604f4189450d8b8', 2, 2),
    '2lyz': (
        '83714711e138985014f0bbb176ed559e413e17fa584405624933f6da17d2c1e8',
        15,
        17,
    ),
    '2pk4': (
        'e7bc5f75c19fa438cc8682153acb57462926129bab4c757b7d9cb57fef8cad7a',
        19,
        19,
    ),
}


def _receipt(case):
    f = panel.MOLECULAR / case / 'static_panel_v1.json'
    return json.loads(f.read_bytes())


@pytest.mark.parametrize('case', PANEL)
def test_the_comparator_rows_keep_source_identity_and_total_coverage(case):
    sha, matched, count = PANEL[case]
    assert (
        sha256(
            (panel.MOLECULAR / case / 'static_panel_v1.json').read_bytes()
        ).hexdigest()
        == sha
    )
    row = _receipt(case)
    pilot = panel._read_pilot(case)
    assert row['schema'] == panel.SCHEMA
    assert row['input_arrays_sha256'] == pilot['input_arrays_sha256']
    assert row['pdb_sha256'] == pilot['pdb_sha256']
    assert row['opencastp']['revision'] == panel.OPENCASTP_REVISION
    features = row['opencastp']['features']
    assert len(features) == count
    assert (
        sum(bool(f['shared_carriers_by_dfnd_component']) for f in features) == matched
    )
    source_components = {str(p['component_id']) for p in row['parents']}
    for feature in features:
        assert set(feature['shared_carriers_by_dfnd_component']) <= source_components


def test_physical_wall_roles_do_not_reduce_to_source_tetrahedron_support():
    for case, support, wall in [('1crn', 5, 9), ('2lyz', 17, 15)]:
        row = _receipt(case)
        roles = row['atom_roles']
        assert roles['feature_id'] == row['anchor_control']['points'][0]['feature_id']
        assert len(roles['support_atom_indices']) == support
        assert len(roles['wall_atom_indices']) == wall
        assert set(roles['wall_atom_indices']) <= set(roles['contactable_atom_indices'])
        lo, hi = roles['volume']['interval_nm3']
        assert roles['volume']['status'] == 'bounded'
        assert 0 < lo <= hi and hi - lo <= 1e-12


def test_the_same_aca_points_have_nested_fit_and_separate_query_owners():
    row = _receipt('2pk4')['ligand']
    a, b = row['cuts']
    assert (a['probe_A'], b['probe_A']) == (1.0, 1.4)
    assert a['input_arrays_sha256'] == b['input_arrays_sha256']
    assert a['retained_atoms'] == b['retained_atoms'] == 630
    assert (a['access']['open'], b['access']['open']) == (8, 5)
    for first, second in zip(a['positions'], b['positions'], strict=True):
        assert first['position_nm'] == second['position_nm']
        assert first['source_atom_index'] == second['source_atom_index']
        assert first['limit_A'] == second['limit_A']
        if second['access'] == 'open':
            assert first['access'] == 'open'
            assert (first['feature_id'], second['feature_id']) == ('POC-1', 'POC-2')


def test_the_multiplanar_opening_has_one_physical_id_and_bounded_area():
    row = _receipt('2pk4')
    multi, planar = row['opening_examples']
    assert (multi['hull_planes'], multi['patches']) == (66, 80)
    assert (planar['hull_planes'], planar['patches']) == (1, 1)
    for example in (multi, planar):
        (parent,) = [
            p for p in row['parents'] if p['feature_id'] == example['feature_id']
        ]
        assert parent['opening_ids'] == [example['opening_id']]
        assert parent['mouth_ids'] == [example['mouth_id']]
        assert example['status'] == 'bounded'
        assert example['interval_nm2'][0] > 0
