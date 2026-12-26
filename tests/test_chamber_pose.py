"""Analytic checks of occupied volume across a registered chamber cut."""

import pickle
from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.tube_core_fields import fixture
from devtools.reference_validator.verify._interval import _exact
from tests.test_feature_pose import _PI, _check, _evaluate
from topomt import pyunitwizard as puw


def _tube(case):
    model = fixture(0.215, 'buried' if case == 'buried' else 'original')
    cut = F(1, 32) if case == 'offset' else F(0)
    if cut:
        model = replace(
            model,
            atoms=tuple(
                replace(a, center=(cut, *a.center[1:])) if a.center[0] == 0 else a
                for a in model.atoms
            ),
        )
    topo = _capture(model)
    (fid,) = [k for k in topo if topo[k].feature_type == 'channel']
    left, right = topo.register_axial_chambers(fid, backend='python')
    assert F(topo.get_part_of_relations(left)[0].position_nm[0]) == cut
    return topo, fid, left, right, cut


def _empty_side(length):
    """Four corner octants per end and four quarter-lenses."""
    a, b, d = F(1, 4), F(5, 16), length
    lens = (a + b - d) ** 2 * (d**2 + 2 * d * (a + b) - 3 * (a - b) ** 2) / (12 * d)
    return _exact(F(9, 16) * d) - _PI * _exact(F(2, 3) * (a**3 + b**3) - lens)


def _cap(radius, height):
    return _PI * _exact(height**2 * (radius - height / 3))


def _bounds(measure):
    return tuple(F(puw.get_value(q, to_unit='nm**3')) for q in measure['interval'])


def _additivity(parent, left, right):
    for field in ('occupied_volume', 'reference_volume'):
        lo, hi = _bounds(parent[field])
        a, b = _bounds(left[field])
        c, d = _bounds(right[field])
        assert max(lo, a + c) <= min(hi, b + d)
        assert b + d - a - c <= F(2, 10**12)


@pytest.mark.parametrize('case,offset', [('original', 0), ('offset', 1), ('buried', 1)])
def test_volume_on_both_sides_of_a_throat(case, offset):
    topo, parent, left, right, cut = _tube(case)
    radius = F(1, 1024) if case == 'buried' else F(1, 8)
    delta = offset * radius / 2
    center = [(float(cut + delta), 0, 0)]
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        rows = [
            _evaluate(topo, k, center, [float(radius)], allow_shared_carriers=False)
            for k in (parent, left, right)
        ]
    whole, a, b = (r['occupancy'] for r in rows)
    assert whole['method'] == 'resident_carrier_power_flux_v1'
    assert set(whole['tetrahedron_ids']) == set(a['tetrahedron_ids']) | set(
        b['tetrahedron_ids']
    )
    split = set(a['tetrahedron_ids']) & set(b['tetrahedron_ids'])
    assert len(split) == (5 if case == 'buried' else 0)
    assert (
        set(a['clipped_tetrahedron_ids']) == set(b['clipped_tetrahedron_ids']) == split
    )
    assert not a['shared_tetrahedron_ids'] and not b['shared_tetrahedron_ids']
    _check(whole['occupied_volume'], _cap(radius, 2 * radius))
    for sign, part in ((-1, a), (1, b)):
        expected = _cap(radius, radius + sign * delta)
        _check(part['occupied_volume'], expected)
        if case != 'buried':
            empty = _empty_side(F(1, 2) - sign * cut)
            _check(part['reference_volume'], empty)
            _check(part['occupied_fraction'], expected / empty, False)
    _additivity(whole, a, b)


def test_tangent_and_cover_in_split_tetrahedra():
    topo, _, left, right, _ = _tube('buried')
    # Positive-volume intersections alone remove space.
    tangent = _evaluate(topo, left, [(0.125, 0, 0)], [0.125])
    _check(tangent['occupancy']['occupied_volume'], _exact(0))
    cover = _evaluate(topo, right, [(0, 0, 0)], [2])
    _check(cover['occupancy']['occupied_fraction'], _exact(1), False)


@pytest.mark.parametrize('case', ['original', 'offset'])
def test_benchlab_sphere_centered_on_the_registered_plane(case):
    topo, parent, left, right, cut = _tube(case)
    pieces = [
        _evaluate(topo, k, [(float(cut), 0, 0)], [0.1])['occupancy']
        for k in (parent, left, right)
    ]
    _additivity(*pieces)
    half = _cap(F(0.1), F(0.1))
    for part, length in zip(pieces[1:], (F(1, 2) + cut, F(1, 2) - cut), strict=True):
        _check(part['occupied_volume'], half)
        _check(part['occupied_fraction'], half / _empty_side(length), False)


def test_buried_sites_move_empty_space_to_dry_carriers_without_changing_the_box():
    from devtools.benchlab.junction_profiles import free_volume_partition
    from devtools.reference_validator.model import Box

    topo, parent, left, right, _ = _tube('buried')
    model = replace(fixture(0.215, 'buried'), probe=F(0))
    cells = topo.dfnd.dfn.region_graph['cells']
    tets = {
        c['tetrahedron_id']: tuple(c['atom_indices'])
        for c in cells
        if c['rule'] != 'flat'
    }
    wet = {c['tetrahedron_id'] for c in cells if c['region_ids']}
    assert len(tets) == 41 and len(wet) == 13
    lo, hi = model.domain.lower, model.domain.upper
    sides = [Box(lo, (0, *hi[1:])), Box((0, *lo[1:]), hi)]
    measured = []
    for fid, side in zip((left, right), sides, strict=True):
        # Build the zero-probe power diagram in a known half-box first,
        # then clip it by all solid cells and integrate triangle fluxes.
        whole, by_id = free_volume_partition(model, tets, section=side)
        predicted = _empty_side(F(1, 2))
        assert whole.lower <= predicted.upper and predicted.lower <= whole.upper
        resident = sum((by_id[i] for i in wet), _exact(0))
        dry = sum((by_id[i] for i in tets.keys() - wet), _exact(0))
        assert dry.lower > 0 and whole.upper - whole.lower < F(1, 10**12)
        check = resident + dry
        assert check.lower <= predicted.upper and predicted.lower <= check.upper
        assert check.upper - check.lower < F(1, 10**12)
        local = _evaluate(topo, fid, [(0, 0, 0)], [0.1])['occupancy']
        _check(local['reference_volume'], resident)
        _check(local['occupied_volume'], _cap(F(0.1), F(0.1)))
        _check(local['occupied_fraction'], _cap(F(0.1), F(0.1)) / resident, False)
        measured.append(local)
    total = _evaluate(topo, parent, [(0, 0, 0)], [0.1])['occupancy']
    _additivity(total, *measured)


def test_reversed_cut_or_different_occurrence_cannot_receive_a_pose():
    topo, _, left, _, _ = _tube('original')
    other, *_ = _tube('original')
    saved = topo.dfnd
    topo.dfnd = other.dfnd
    with pytest.raises(ValueError, match='occurrence'):
        _evaluate(topo, left, [(0, 0, 0)], [0.1])
    topo.dfnd = saved
    topo._part_of[left] = replace(topo._part_of[left], side='positive')
    with pytest.raises(ValueError, match='support'):
        _evaluate(topo, left, [(0, 0, 0)], [0.1])


def test_reloaded_chamber_keeps_its_own_denominator():
    topo, _, left, _, _ = _tube('offset')
    saved = pickle.loads(pickle.dumps(topo))
    saved.rename_feature(left, 'local')
    row = _evaluate(saved, 'local', [(0, 0, 0)], [0.1])
    assert row['part_of'].child_id == 'local'
    assert tpm.get_attribution(row)['references']
    _check(row['occupancy']['reference_volume'], _empty_side(F(17, 32)))
    _check(row['occupancy']['occupied_volume'], _cap(F(0.1), F(0.1) + F(1, 32)))
