"""Independent checks for passage restrictions on a symmetric and a shifted floor."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import pass_restriction_reference as ref
from devtools.benchlab import surface_wall_sweep as sweep


@pytest.mark.parametrize(
    'case,height,gaps,windows',
    [
        ('symmetric', 0, [], 0),
        ('asymmetric', 0, ['north'], 2),
        ('symmetric', 1, ['north', 'south'], 12),
        ('asymmetric', 1, ['north', 'south'], 12),
    ],
)
def test_divider_and_original_hull_have_distinct_supports(case, height, gaps, windows):
    model, _, _ = sweep.fixture(case)
    cutoff = ref.HEIGHTS[height]
    assert ref.low_passes(model, cutoff) == gaps
    sides = ref.windows(model, cutoff)
    assert len(sides) == 12
    assert sum(is_open for _, is_open in sides.values()) == windows
    for sign in (-1, 1):
        assert (
            sum(is_open and xyz[0] * sign > 0 for xyz, is_open in sides.values())
            == windows // 2
        )
    paths = ref.paths(case)
    for name in ('north', 'south', 'upper'):
        assert (max(p[2] for p in paths[name]) <= cutoff) == (name in gaps)
        assert paths[name][0] == paths['left'][0]
        assert paths[name][-1] == paths['right'][0]


def test_tangent_contact_cannot_open_a_path():
    assert not ref.admits(F(3, 4), F(2))
    assert ref.admits(F(3, 4) + F(1, 2**55), F(2))


def test_an_observed_route_cannot_certify_absence_of_another_pass():
    model, _, _ = sweep.fixture('symmetric')
    paths = ref.paths('symmetric')
    paths['north'] = paths['south']
    with pytest.raises(ArithmeticError):
        ref.check_routes(model, paths)


def test_splitting_at_the_virtual_ceiling_does_not_create_physical_exits():
    model, _, _ = sweep.fixture('symmetric')
    references = ref.sectors(model, ref.HEIGHTS[0], ref.paths('symmetric'))
    assert len(references) == 4
    for key, row in references.items():
        assert row['regions'] == 1 and row['openings'] > 0
        assert row['physical_exit_witnesses'] == (
            [] if key.startswith('low') else ['roof']
        )


def test_each_half_includes_the_window_on_its_outer_end_face():
    model, _, _ = sweep.fixture('asymmetric')
    rows = ref.sectors(model, ref.HEIGHTS[0], ref.paths('asymmetric'))
    assert rows['low_left']['physical_exit_witnesses'] == ['west1']
    assert rows['low_right']['physical_exit_witnesses'] == ['east1']


@pytest.mark.parametrize('case', sweep.CASES)
def test_checked_volume_and_sector_memberships_are_conservative(case):
    source = ref.read(case)
    full = source['full']
    original = {row['cap_nm']: row for row in sweep.read_reference()[case]['receipts']}
    assert full['topology_sha256'] == original['3/4']['certificate_sha256']
    assert full['regions'] == full['openings'] == 1
    for layer in source['layers']:
        cap = layer['clipped']
        if layer['cap_nm'] in original:
            assert (
                cap['topology_sha256']
                == original[layer['cap_nm']]['certificate_sha256']
            )
        assert cap['regions'] == (1 if layer['low_passes'] else 2)
        pieces = layer['sectors']
        for band in ('low', 'high'):
            left, right = [pieces[f'{band}_{side}'] for side in ('left', 'right')]
            assert left['regions'] == right['regions'] == 1
            a, b = map(F, left['volume_nm3'])
            c, d = map(F, right['volume_nm3'])
            assert max(a, c) <= min(b, d)
        for total, parts in [
            (cap, [pieces['low_left'], pieces['low_right']]),
            (full, list(pieces.values())),
        ]:
            lo, hi = map(F, total['volume_nm3'])
            assert ref.REQUEST.satisfied(lo, hi)
            assert sum(F(p['volume_nm3'][0]) for p in parts) <= hi
            assert sum(F(p['volume_nm3'][1]) for p in parts) >= lo
