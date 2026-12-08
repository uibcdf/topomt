from fractions import Fraction as F
from math import pi

import pytest

from devtools.benchlab.junction_profiles import free_volume_partition
from devtools.reference_validator.model import Atom, Box, Model, Tetrahedron, point


def _octant():
    corners = [point(p) for p in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))]
    atoms = [Atom(i, p, F(1, 4) if i == 0 else F(0)) for i, p in enumerate(corners)]
    atoms.append(Atom(4, point((F(1, 2), F(1, 2), 0)), F(0)))
    return Model(tuple(atoms), F(0), Tetrahedron(tuple(corners)), '0' * 64)


def test_octant_free_volume_is_conserved_under_subdivision():
    model = _octant()
    whole, regions = free_volume_partition(model, {11: (0, 1, 4, 3), 12: (0, 4, 2, 3)})
    reference = (1 - pi / 64) / 6
    assert float(whole.lower) == pytest.approx(reference, abs=1e-14)
    assert float(whole.upper - whole.lower) < 1e-12
    assert all(
        float(v.lower) == pytest.approx(reference / 2, abs=1e-14)
        for v in regions.values()
    )
    a, b = regions.values()
    assert max((a + b).lower, whole.lower) <= min((a + b).upper, whole.upper)


def test_overlapping_or_missing_free_carriers_cannot_report_a_profile():
    with pytest.raises(ValueError, match='overlap'):
        free_volume_partition(_octant(), {1: (0, 1, 2, 3), 2: (0, 1, 4, 3)})
    with pytest.raises(ValueError, match='whole'):
        free_volume_partition(_octant(), {1: (0, 1, 4, 3)})


def test_fixed_sections_split_each_wet_region_and_conserve_the_crossed_carriers():
    model = _octant()
    carriers = {11: (0, 1, 4, 3), 12: (0, 4, 2, 3)}
    bottom = Box(point((0, 0, 0)), point((1, 1, F(1, 2))))
    top = Box(point((0, 0, F(1, 2))), point((1, 1, 1)))
    upper, up = free_volume_partition(model, carriers, section=top)
    lower, down = free_volume_partition(model, carriers, section=bottom)
    whole, regions = free_volume_partition(model, carriers)
    # The upper half by height contains a similar tetrahedron at half scale.
    # Its interior is entirely outside the atom at the origin.
    assert upper.lower <= F(1, 48) <= upper.upper
    for i in carriers:
        assert up[i].lower <= F(1, 96) <= up[i].upper
        combined = up[i] + down[i]
        assert max(regions[i].lower, combined.lower) <= min(
            regions[i].upper, combined.upper
        )
    combined = upper + lower
    assert max(whole.lower, combined.lower) <= min(whole.upper, combined.upper)
    touching = Box(point((0, 0, 1)), point((1, 1, 2)))
    empty, parts = free_volume_partition(model, carriers, section=touching)
    assert empty.lower == empty.upper == 0
    assert all(v.lower == v.upper == 0 for v in parts.values())
    with pytest.raises(ValueError, match='whole'):
        free_volume_partition(model, {11: carriers[11]}, section=top)


def test_only_a_completed_volume_integration_credits_geometry():
    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('depth profile geometry'):
        free_volume_partition(_octant(), {11: (0, 1, 2, 3)})
        uses = ackredit.get_attribution().to_dict()['uses']
        assert uses and all(
            use['used_by'].endswith('free_volume_partition') for use in uses
        )
        assert {
            (use['context']['software'], use['context']['route']) for use in uses
        } == {('TopoMT', 'benchlab')}
    with ackredit.session('incomplete volume partition'):
        with pytest.raises(ValueError, match='whole'):
            free_volume_partition(_octant(), {11: (0, 1, 4, 3)})
        assert not ackredit.get_attribution().to_dict()['items']


def test_log_ratio_uses_opposite_bounds_and_preserves_unsupported_bins():
    from decimal import Decimal, localcontext

    from devtools.benchlab.junction_profile_study import log_volume_ratio
    from devtools.reference_validator.verify._interval import _exact, _Interval

    with localcontext() as ctx:
        ctx.prec = 65
        bounds = log_volume_ratio(_Interval(F(2), F(3)), _Interval(F(4), F(5)))
        lo, hi = map(Decimal, bounds)
        assert lo <= (Decimal(2) / 5).ln() < (Decimal(3) / 4).ln() <= hi
        assert hi - lo < Decimal('0.629')
    assert log_volume_ratio(_exact(1), _exact(0)) == ['Infinity'] * 2
    assert log_volume_ratio(_exact(1), _Interval(F(0), F(1)))[1] == 'Infinity'
    assert log_volume_ratio(_exact(0), _exact(0)) == [None, None]


def test_retained_volumes_keep_long_exact_sums_readable_without_losing_precision():
    from devtools.benchlab.junction_profile_study import _reported_volumes
    from devtools.reference_validator.verify._interval import _exact

    v = F(1, 3) + F(1, 10**5000 + 1)
    whole, parts = _reported_volumes(_exact(2 * v), {1: _exact(v), 2: _exact(v)})
    for bound, exact in [(whole, 2 * v), (parts[1], v), (parts[2], v)]:
        assert bound.lower <= exact <= bound.upper
        assert bound.upper - bound.lower <= F(1, 2**128)
        assert F(str(bound.upper)) == bound.upper


def test_y_profiles_reproduce_fine_and_grouped_weights_from_original_evidence():
    import json
    from hashlib import sha256
    from math import fsum

    from devtools.benchlab.junction_profile_study import (
        MOUTHS,
        SOURCE_SHA,
        STUDY,
        WALK_SHA,
        _inputs,
        _profiles,
    )
    from devtools.reference_validator.verify._interval import _Interval

    saved = json.loads((STUDY / 'profiles.json').read_bytes())
    model, carriers, comp, walk, credit = _inputs()
    assert saved['model_sha256'] == model.digest
    assert saved['source_sha256'] == SOURCE_SHA and saved['walk_sha256'] == WALK_SHA
    assert (
        saved['protocol_sha256']
        == sha256((STUDY / 'protocol.md').read_bytes()).hexdigest()
    )
    assert saved['input_attribution'] == credit and saved['mouth_order'] == list(MOUTHS)
    assert len(carriers) == len(saved['regions']) == 85 and len(saved['groups']) == 71
    weights = {
        row['id']: _Interval(*(F(bound) / 1000 for bound in row['volume_A3']))
        for row in saved['regions']
    }
    assert set(weights) == set(carriers) and min(v.lower for v in weights.values()) > 0
    assert all(saved[k] == value for k, value in _profiles(comp, walk, weights).items())
    whole = list(map(F, saved['whole_volume_A3']))
    summed = list(map(F, saved['summed_region_volume_A3']))
    assert max(whole[0], summed[0]) <= min(whole[1], summed[1])
    assert max(whole[1], summed[1]) - min(whole[0], summed[0]) <= F(1, 10**6)
    assert float(whole[0]) == pytest.approx(78.71077215, abs=1e-8)
    for layers in [
        *saved['fine_depth_profiles'].values(),
        saved['grouped_nearest_profile'],
    ]:
        assert layers[0]['delta_F_kBT'] == ['0', '0']
        assert [sum(F(row['volume_A3'][j]) for row in layers) for j in (0, 1)] == summed
        for src in ('all', *MOUTHS):
            assert fsum(row['visit_fraction'][src] for row in layers) == pytest.approx(
                1
            )
    group = next(g for g in saved['groups'] if 20 in g['members'])
    assert group['members'] == [9, 11, 20] and group['member_hop_ranges'] == [
        [16, 17],
        [13, 13],
        [14, 15],
    ]
    assert saved['region_comparison']['negative_log_visit_ratio'][
        'all'
    ] == pytest.approx(0.4054651081)
    assert float(saved['region_comparison']['delta_F_kBT'][0]) == pytest.approx(
        1.1766826194
    )
    eighth = saved['fine_depth_profiles']['nearest'][8]
    assert eighth['members'] == 5 and float(eighth['delta_F_kBT'][0]) == pytest.approx(
        -3.5423602152
    )
