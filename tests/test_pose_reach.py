"""Physical probe reach on an aligned pose, independent of resident occupancy."""

import pickle
from fractions import Fraction as F
from itertools import combinations

import pytest

import topomt as tpm
from devtools.reference_validator.verify._interval import _exact
from devtools.tests.test_pose_mixed import (
    BENT,
    CHAIN,
    LONG,
    SINGLE,
    WINDOW,
    _bent_reference,
    _long_reference,
    _reference,
)
from devtools.tests.test_pose_reach import ZERO, _case, _four, _prism, _sphere
from tests.test_feature_pose import _box
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError


def _args(pose):
    return dict(
        pose_coordinates=puw.quantity(
            [[float(x) for x in a.center] for a in pose], 'nm'
        ),
        pose_radii=puw.quantity([float(a.radius) for a in pose], 'nm'),
        pose_atom_indices=[a.source_id for a in pose],
        pose_id='fragment',
    )


def _nm3(q):
    return F(puw.get_value(q, to_unit='nm**3'))


def _check(row, truth, whole):
    # The reflection proof adds a symmetric shell error even to zero mass.
    truth = truth.clip(F(0), whole.upper)
    lo, hi = map(_nm3, row['interval'])
    assert 0 <= lo <= truth.lower <= truth.upper <= hi
    assert hi - lo <= whole.lower / 10**8
    if row['volume'] is not None:
        assert lo <= _nm3(row['volume']) <= hi


def _distribution(row, ids, whole, classes, outside=ZERO, clash=ZERO):
    def mass(where):
        return sum(
            (v for group, v in classes.items() if where(group.intersection(ids))), ZERO
        )

    assert row['status'] == 'bounded'
    assert _nm3(row['unresolved_upper']) <= whole.lower / 10**8
    _check(row['pose_volume'], whole, whole)
    _check(row['outside'], outside, whole)
    _check(row['clash'], clash, whole)
    _check(row['occupied'], whole - outside - clash, whole)
    _check(row['reached'], mass(bool), whole)
    _check(row['unreached'], mass(lambda k: not k), whole)
    _check(row['shared'], mass(lambda k: len(k) >= 2), whole)
    assert set(row['by_feature']) == set(ids)
    for fid in ids:
        _check(row['by_feature'][fid], mass(lambda k: fid in k), whole)
    assert row['owner_sets_complete'] and len(row['by_owner_set']) == 2 ** len(ids)
    for n in range(len(ids) + 1):
        for subset in combinations(sorted(ids), n):
            _check(row['by_owner_set'][subset], mass(lambda k: k == set(subset)), whole)


@pytest.mark.parametrize('large', [False, True])
def test_four_gate_balls_count_each_location_once(large):
    model, topo, left, right = _case(large)
    pose = _four()
    before = topo.to_records()
    one = _sphere(pose[0].radius)
    owners = (left, right)
    row = topo.evaluate_pose_reach(owners, **_args(pose))
    classes = {
        frozenset(): one + one if large else one,
        frozenset([left]): one,
        frozenset([right]): one,
        frozenset(owners): ZERO if large else one,
    }
    _distribution(row, owners, one * _exact(4), classes)
    assert row['component_keys'] == {k: topo[k].component_key for k in owners}
    assert row['result_key'] == topo.dfnd.dfn.parameters['result_key']
    assert F(puw.get_value(row['probe_radius'], to_unit='nm')) == model.probe
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        args = _args(pose[::-1])
        args['pose_coordinates'] = puw.convert(args['pose_coordinates'], to_unit='pm')
        single = topo.evaluate_pose_reach(left, **args)
    _distribution(single, (left,), one * _exact(4), classes)
    assert single['shared']['status'] == 'exact'
    assert topo.to_records() == before


@pytest.fixture(scope='module')
def prism_reference():
    prism = _prism()[:3]
    return prism, _reference(prism[0], prism[2], SINGLE)


def test_all_eight_classes_projection_and_insufficient_budget(prism_reference):
    (_, topo, ids), reference = prism_reference
    args = _args(SINGLE)
    row = topo.evaluate_pose_reach(ids[::-1], **args)
    _distribution(row, ids, *reference)
    _distribution(topo.evaluate_pose_reach(ids[1:], **args), ids[1:], *reference)
    strict = topo.evaluate_pose_reach(ids, **args, max_unresolved_fraction=0)
    assert strict['status'] == 'unresolved'
    assert strict['unresolved_upper'] == row['unresolved_upper']
    for key, item in strict['by_owner_set'].items():
        assert item['interval'] == row['by_owner_set'][key]['interval']
        assert _nm3(item['interval'][0]) > 0 and item['volume'] is None


def test_chain_of_overlapping_pose_balls(prism_reference):
    (model, topo, ids), _ = prism_reference
    row = topo.evaluate_pose_reach(ids, **_args(CHAIN))
    _distribution(row, ids, *_reference(model, ids, CHAIN))


def test_long_pose_extends_only_triple_and_unreached_sets(prism_reference):
    (model, topo, ids), reference = prism_reference
    row = topo.evaluate_pose_reach(ids, **_args(LONG))
    _distribution(row, ids, *_long_reference(model, ids, reference))


def test_bent_pose_splits_all_four_parts_of_the_balance(prism_reference):
    model, topo, ids, _ = _prism(with_clash=True)
    original, reference = prism_reference
    whole, clash, classes = _bent_reference(original, reference, model, ids)
    window = puw.quantity(
        [list(map(float, p)) for p in (WINDOW.lower, WINDOW.upper)], 'nm'
    )
    row = topo.evaluate_pose_reach(ids, **_args(BENT), window=window)
    _distribution(row, ids, whole, classes, whole / _exact(2), clash)
    assert _nm3(row['shared']['interval'][0]) > 0
    assert all(
        _nm3(row[k]['interval'][0]) > 0
        for k in ('outside', 'clash', 'reached', 'unreached')
    )


def test_one_completed_calculation_keeps_pose_support_policy_and_credit(monkeypatch):
    ackredit = pytest.importorskip('ackredit')
    _, topo, left, right = _case(False)
    args = _args(_four())
    args.update(participants={'a': [0, 1], 'b': [1, 2, 3]}, pose_structure_index=9)
    with ackredit.session('probe bodies'), ackredit.capture('pose') as log:
        row = topo.evaluate_pose_reach([left, right], **args, source_depth=1)
    assert [use['used_by'] for use in log.attribution.to_dict()['uses']] == [
        'topomt.dfnd.pose_reach._evaluate_pose_reach'
    ]
    old_id = topo.input_context.source_id
    topo.rename_feature(left, 'renamed')
    monkeypatch.setattr(tpm._ackredit, 'backend', lambda: None)
    again = topo.evaluate_pose_reach(['renamed', right], **args, source_depth=1)
    assert again['scientific_attribution']['status'] == 'unavailable'
    assert (
        again['source_attribution']
        == row['source_attribution']
        == topo.dfnd.attribution
    )
    args['pose_coordinates'][0, 0] = puw.quantity(30, 'nm')
    saved = pickle.loads(pickle.dumps(row))
    credit = tpm.get_attribution(saved)
    assert credit and credit['references']
    assert saved['source_id'] == saved['reference_input'].source_id == old_id
    assert saved['pose']['structure_index'] == 9
    assert saved['pose']['participants']['a'] == (0, 1)
    assert saved['pose']['key'] == again['pose']['key']
    assert puw.get_value(saved['pose']['coordinates'], to_unit='nm')[0, 0] < 0
    assert saved['source_depth'] == 1 and saved['max_unresolved_fraction'] == 1e-8
    assert saved['component_keys'][left] == again['component_keys']['renamed']
    assert saved['by_feature'][left] == again['by_feature']['renamed']


def test_reject_unavailable_and_foreign_support_and_invalid_arguments():
    _, topo, fid, _ = _case(False)
    args = _args(SINGLE)
    for ids in ([], [fid, fid], ''):
        with pytest.raises(ArgumentError):
            topo.evaluate_pose_reach(ids, **args)
    for value in (-1, 1.1, True, float('nan')):
        with pytest.raises(ArgumentError):
            topo.evaluate_pose_reach(fid, **args, max_unresolved_fraction=value)
    for window in (
        [[0] * 3, [1] * 3],
        puw.quantity([[0] * 3, [1] * 3], 'ps'),
        puw.quantity([[0] * 3], 'nm'),
        puw.quantity([[0] * 3, [1, 1, 0]], 'nm'),
    ):
        with pytest.raises(ArgumentError):
            topo.evaluate_pose_reach(fid, **args, window=window)
    with pytest.raises(ValueError, match='Mapped pose'):
        topo.evaluate_pose_reach(fid, **args, reference_atom_map={0: 0})
    mouth = next(k for k in topo if topo[k].feature_type == 'mouth')
    with pytest.raises(ValueError, match='parent'):
        topo.evaluate_pose_reach(mouth, **args)
    other, _ = _box()
    topo.dfnd = other.dfnd
    with pytest.raises(ValueError, match='source'):
        topo.evaluate_pose_reach(fid, **args)
    topo.dfnd = None
    with pytest.raises(ValueError, match='captured'):
        topo.evaluate_pose_reach(fid, **args)


def test_coincident_mapped_and_repeated_balls_and_disjoint_window():
    topo, fid = _box()
    args = dict(
        pose_coordinates=puw.quantity([[-1] * 3] * 3, 'nm'),
        pose_radii=puw.quantity([0.0625, 0.125, 0.125], 'nm'),
        pose_id='corner',
        reference_atom_map={1: 23},
    )
    row = topo.evaluate_pose_reach(fid, **args)
    whole = _sphere(F(1, 8))
    _check(row['pose_volume'], whole, whole)
    _check(row['clash'], whole / _exact(8), whole)
    _check(row['outside'], whole * _exact(F(7, 8)), whole)
    for k in ('occupied', 'reached', 'unreached', 'shared'):
        assert row[k]['status'] == 'exact'
        _check(row[k], ZERO, whole)
    window = puw.quantity([[2, 2, 2], [3, 3, 3]], 'nm')
    other = topo.evaluate_pose_reach(fid, **args, window=window)
    _check(other['outside'], whole, whole)
    _check(other['clash'], ZERO, whole)


def test_clash_counts_overlapping_reference_sites_once():
    from topomt.dfnd.core.pose_geometry import _Ball, _cube, _inside, _steric_split
    from topomt.dfnd.core.probe_regions import ProbeAtlas

    # Each reference sphere is entirely inside the target. Their lens
    # takes 5/16 of one of the two spheres.
    centers = [(F(x, 8), F(0), F(0)) for x in (-1, 1)]
    atlas = ProbeAtlas(centers, [F(1, 4)] * 2, F(1, 8))
    atoms = tuple(_Ball(c, F(1, 4)) for c in centers)
    ball = _Ball((F(0),) * 3, F(1))
    cell = _cube(ball)
    clash, free = _steric_split(cell, ball, _inside(cell, ball), atlas, atoms)
    truth = _sphere(F(1, 4)) * _exact(F(27, 16))
    assert clash.lower <= truth.upper and truth.lower <= clash.upper
    assert clash.upper - clash.lower < F(1, 10**40)
    expected_free = _sphere(F(1)) - truth
    assert free.lower <= expected_free.upper and expected_free.lower <= free.upper


def test_four_partial_sources_do_not_turn_unknown_sets_into_zero():
    from topomt.dfnd.core.body_sweep import _Cloud
    from topomt.dfnd.core.pose_geometry import _ZERO, _Ball, _cube, _inside
    from topomt.dfnd.core.shore_reach import _projectable
    from topomt.dfnd.pose_reach import _assign, _volumes

    ball = _Ball((F(0),) * 3, F(1))
    cell = _cube(ball)
    whole = _inside(cell, ball)
    groups = {}
    for name, xyz in zip(
        'abcd', ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)), strict=True
    ):
        cloud = _projectable((xyz,))
        groups[name] = (_Cloud(cloud, cloud),)
    proof = _assign(ball, cell, whole, cell[0], groups, F(1), 1)
    row = _volumes(whole, _ZERO, _ZERO, whole, proof, 1e-8)
    assert row['status'] == 'unresolved' and not row['owner_sets_complete']
    assert ('a', 'c') not in row['by_owner_set']
    assert _nm3(row['unresolved_upper']) >= whole.upper
    assert row['unreached']['volume'] is None
    assert _nm3(row['unreached']['interval'][0]) == 0
    for hit in row['by_feature'].values():
        _check(hit, _sphere(F(1)) * _exact(F(5, 16)), _sphere(F(1)))


@pytest.mark.parametrize('name', ['original', 'buried'])
def test_probe_body_reach_in_dry_tetrahedra(name):
    from devtools.benchlab.bounded_feature_ownership import _capture
    from devtools.benchlab.chamber_atom_roles import _tube_model

    model, _ = _tube_model(name)
    topo = _capture(model)
    (fid,) = (k for k in topo if topo[k].feature_type == 'channel')
    row = topo.evaluate_pose_reach(
        fid,
        puw.quantity([[-19 / 64, 17 / 64, 1 / 64]], 'nm'),
        puw.quantity([0.1], 'nm'),
        pose_id='beyond-shore',
    )
    whole = _sphere(F(0.1))
    _distribution(row, (fid,), whole, {frozenset([fid]): whole})
