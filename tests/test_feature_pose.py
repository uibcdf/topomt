"""Analytic tests for contact and unexpanded resident-carrier occupancy."""

import pickle
from fractions import Fraction as F
from itertools import product

import numpy as np
import pytest

import topomt as tpm
from devtools.reference_validator.verify._interval import _exact, _pi
from tests.test_feature_face_contacts import _result
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result


def _box(width=1):
    mesh = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(list(product((-width, width), (-1, 1), (-1, 1))), 'nm'),
        puw.quantity([0.125] * 8, 'nm'),
        atom_indices=[23, 4, 16, 31, 42, 1, 8, 9],
    )
    raw = mesh.get_topography(
        query=DFNDQuery(
            probe_radius=0.125,
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        backend='python',
        workers=1,
        min_size=0,
    )
    topo = _topography_from_dfnd_result(None, mesh, raw)
    (fid,) = [k for k in topo if topo[k].feature_type != 'mouth']
    return topo, fid


def _evaluate(topo, fid, centers, radii, **options):
    options.setdefault('cutoff', puw.quantity(0.5, 'nm'))
    return topo.evaluate_feature_pose(
        fid,
        puw.quantity(centers, 'nm'),
        puw.quantity(radii, 'nm'),
        pose_id='test',
        **options,
    )


def _check(row, expected, volume=True):
    def scalar(x):
        return F(puw.get_value(x, to_unit='nm**3') if volume else x)

    lo, hi = map(scalar, row['interval'])
    assert lo <= expected.lower <= expected.upper <= hi
    assert lo <= scalar(row['value']) <= hi
    assert hi - lo <= min(F(1, 10**12), lo / 10**9)
    assert row['status'] == ('zero' if hi == 0 else 'bounded')


_PI = _pi(160)
_EMPTY = _exact(8) - _PI * _exact(F(4, 3) / 8**3)
_BALL = _PI * _exact(F(4, 3) / 4**3)


@pytest.mark.parametrize(
    'centers,radii,expected',
    [
        ([(2, 0, 0)], [0.25], _exact(0)),
        ([(1.25, 0, 0)], [0.25], _exact(0)),
        ([(0, 0, 0)], [0.25], _BALL),
        ([(1, 0, 0)], [0.25], _BALL / _exact(2)),
        ([(0, 0, 0)], [2], _EMPTY),
        ([(0, 0, 0)] * 2, [0.25, 0.25], _BALL),
        ([(0, 0, 0)] * 2, [0.125, 0.25], _BALL),
        # Centers one radius apart. The lens is 5/16 of one ball.
        ([(-0.125, 0, 0), (0.125, 0, 0)], [0.25, 0.25], _BALL * _exact(F(27, 16))),
    ],
)
def test_occupied_union_matches_analytic_volumes(centers, radii, expected):
    topo, fid = _box()
    with puw.context(standard_units=['pm', 'ps', 'radians']):
        row = _evaluate(topo, fid, centers, radii)
    occ = row['occupancy']
    assert occ['status'] == 'computed'
    _check(occ['reference_volume'], _EMPTY)
    _check(occ['occupied_volume'], expected)
    # A covering sphere gives U/U = 1 with the very same denominator.
    ratio = _exact(1) if expected is _EMPTY else expected / _EMPTY
    _check(occ['occupied_fraction'], ratio, False)
    assert row['reference_input'].radii_model == 'provided'
    assert row['pose']['radii_model'] == 'provided'


def test_contacts_at_cutoff_require_a_real_map_and_union_shared_membership():
    topo, fid = _box()
    record = _evaluate(
        topo,
        fid,
        [(-1, -1, -1), (-1, -1, -0.5), (0, 0, 0)],
        [0.125] * 3,
        pose_atom_indices=[23, 18, 40],
        participants={'a': [23, 18], 'b': [18, 40]},
        reference_atom_map={23: 23},
        include_occupancy=False,
    )
    assert record['contacts']['pairs'] == ((23, 18),)
    assert record['contacts']['by_participant'] == {'a': ((23, 18),), 'b': ((23, 18),)}
    assert record['occupancy']['status'] == 'not_computed'
    independent = _evaluate(topo, fid, [(-1, -1, -1)], [0.125], pose_atom_indices=[23])
    assert independent['contacts']['pairs'] == ((23, 23),)
    _check(independent['occupancy']['occupied_volume'], _exact(0))
    assert not _evaluate(topo, fid, [(0, 0, 0)], [0.25])['contacts']['pairs']


def test_pose_is_historical_and_does_not_retriangulate_the_reference():
    topo, fid = _box()
    coords = puw.quantity(np.zeros((1, 3)), 'angstroms')

    def assess():
        return topo.evaluate_feature_pose(
            fid,
            coords,
            puw.quantity([2.5], 'angstroms'),
            pose_id='candidate',
            cutoff=puw.quantity(5, 'angstroms'),
        )

    before = topo.to_records()
    a = assess()
    coords[0, 0] = puw.quantity(20, 'angstroms')
    b = assess()
    assert topo.to_records() == before
    assert a['result_key'] == b['result_key']
    assert a['pose']['key'] != b['pose']['key']
    historical = pickle.loads(pickle.dumps(a))
    credit = tpm.get_attribution(historical)
    assert credit and credit['references']
    assert puw.get_value(historical['pose']['coordinates'], to_unit='nm')[0, 0] == 0
    _check(historical['occupancy']['occupied_volume'], _BALL)
    _check(b['occupancy']['occupied_volume'], _exact(0))
    other, oid = _box(2)
    c = _evaluate(other, oid, [(0, 0, 0)], [0.25])
    assert c['mesh_key'] != a['mesh_key']
    _check(c['occupancy']['reference_volume'], _EMPTY + _exact(8))


def test_concentric_pose_extends_only_the_reference_octant():
    topo, fid = _box()
    result = _evaluate(topo, fid, [(-1, -1, -1)], [0.25])
    _check(result['occupancy']['occupied_volume'], _BALL * _exact(F(7, 64)))


def test_unrequested_occupancy_and_failed_estimation_remain_distinct(monkeypatch):
    from topomt.dfnd import feature_pose

    topo, fid = _box()

    def fail(*args):
        raise ArithmeticError('volume failed')

    monkeypatch.setattr(feature_pose, '_free_carrier_volume', fail)
    monkeypatch.setattr(tpm._ackredit, 'backend', lambda: None)
    row = _evaluate(topo, fid, [(0, 0, 0)], [0.25], include_occupancy=False)
    assert row['occupancy']['status'] == 'not_computed'
    credit = tpm.get_attribution(row)
    assert credit and credit['status'] == 'unavailable'
    with pytest.raises(ArithmeticError, match='volume failed'):
        _evaluate(topo, fid, [(0, 0, 0)], [0.25])


def test_shared_carriers_are_identified_and_never_treated_as_disjoint_pockets():
    topo = _result(1.4)
    records = [
        _evaluate(topo, fid, [(0, 0, 0)], [0.125])
        for fid in topo
        if topo[fid].feature_type == 'pocket'
    ]
    a, b = records
    assert a['component_key'] != b['component_key']
    assert a['occupancy']['shared_tetrahedron_ids']
    assert set(a['occupancy']['shared_tetrahedron_ids']) == (
        set(a['occupancy']['tetrahedron_ids']) & set(b['occupancy']['tetrahedron_ids'])
    )
    for row in records:
        guarded = _evaluate(
            topo, row['feature_id'], [(0, 0, 0)], [0.125], allow_shared_carriers=False
        )
        assert guarded['contacts'] == row['contacts']
        assert guarded['occupancy'] == dict(
            status='unsupported',
            reason='shared_resident_carriers',
            shared_tetrahedron_ids=row['occupancy']['shared_tetrahedron_ids'],
        )


def test_reject_ambiguous_pose_geometry_and_units():
    topo, fid = _box()
    for options in (
        {'allow_shared_carriers': 1},
        {'pbc': True},
        {'alignment': 'fit'},
        {'cutoff': 0.5},
        {'cutoff': puw.quantity(2, 'ps')},
        {'pose_atom_indices': [False]},
        {'participants': {'ghost': [8]}},
        {'reference_atom_map': {0: 23}},
    ):
        with pytest.raises((ArgumentError, ValueError)):
            _evaluate(topo, fid, [(0, 0, 0)], [0.25], **options)
    for xyz, r in [
        ([[(0, 0, 0)]], [0.25]),
        ([(0, 0, 0)], [-1]),
        ([(0, 0, 0)], []),
        ([(np.nan, 0, 0)], [0.25]),
    ]:
        with pytest.raises((ArgumentError, ValueError)):
            _evaluate(topo, fid, xyz, r)


def test_undefined_and_uncertain_denominators():
    from topomt.dfnd.feature_pose import _occupancy_bounds

    zero = (F(0), F(0))
    result = _occupancy_bounds(zero, zero)
    assert result['occupied_volume']['status'] == 'zero'
    assert result['occupied_fraction'] == dict(
        status='undefined', value=None, interval=None
    )
    uncertain = _occupancy_bounds((F(0), F(1, 10**15)), zero)
    assert uncertain['occupied_fraction']['status'] == 'unresolved'
    assert uncertain['occupied_fraction']['value'] is None
    with pytest.raises(ArithmeticError):
        _occupancy_bounds((F(1), F(1)), (F(2), F(2)))


def test_nonvertex_intrusion_is_a_spherical_cap_and_full_cover_has_no_vacancy():
    from topomt.dfnd.core.probe_regions import ProbeAtlas
    from topomt.dfnd.core.region_volume import _free_carrier_volume

    ids = (0, 1, 2, 3)
    corners = [(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4)]
    base = ProbeAtlas(corners, [0.125] * 4, 0)
    xyz = [*corners, (1, 1, -0.125)]
    extra = ProbeAtlas(xyz, [0.125] * 4 + [0.25], 0)
    a, b = _free_carrier_volume(base, ids)
    c, d = _free_carrier_volume(extra, ids)
    # The fifth center lies below z=0. Only a cap of height 1/8 enters T.
    cap = _PI * _exact(F(1, 8) ** 2 * (F(1, 4) - F(1, 24)))
    assert a - d <= cap.lower <= cap.upper <= b - c
    assert b - c - (a - d) < F(1, 10**12)
    covered = ProbeAtlas(xyz, [0.125] * 4 + [8], 0)
    assert _free_carrier_volume(covered, ids) == (0, 0)


def test_two_chamber_tube_pose_matches_the_empty_box_minus_clipped_balls():
    from devtools.benchlab.bounded_feature_ownership import _capture
    from devtools.benchlab.tube_core_fields import fixture

    topo = _capture(fixture(0.215, 'original'))
    (fid,) = [k for k in topo if topo[k].feature_type == 'channel']
    left, right = topo.register_axial_chambers(fid, backend='python')

    def measure(target):
        return _evaluate(
            topo, target, [(-0.3125, 0, 0)], [0.1], cutoff=puw.quantity(0.58, 'nm')
        )

    parent = measure(fid)
    # Eight corner octants, four middle quarter-balls, eight quarter-lenses.
    a, b, d = F(1, 4), F(5, 16), F(1, 2)
    lens = (a + b - d) ** 2 * (d**2 + 2 * d * (a + b) - 3 * (a - b) ** 2) / (12 * d)
    empty = _exact(F(9, 16)) - _PI * _exact(F(4, 3) * (a**3 + b**3) - 2 * lens)
    ball = _PI * _exact(F(4, 3) * F(0.1) ** 3)
    _check(parent['occupancy']['reference_volume'], empty)
    _check(parent['occupancy']['occupied_volume'], ball)
    _check(parent['occupancy']['occupied_fraction'], ball / empty, False)
    left_result, right_result = measure(left), measure(right)
    assert left_result['part_of'].parent_id == fid
    assert (
        left_result['contacts']['pairs']
        == parent['contacts']['pairs']
        == tuple((i, 0) for i in range(4))
    )
    assert not right_result['contacts']['pairs']
    for record, expected in ((left_result, ball), (right_result, _exact(0))):
        local = record['occupancy']
        half = empty / _exact(2)
        assert local['method'] == 'axial_chamber_power_flux_v1'
        _check(local['reference_volume'], half)
        _check(local['occupied_volume'], expected)
        _check(local['occupied_fraction'], expected / half, False)
