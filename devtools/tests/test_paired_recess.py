"""Check both terminal sites and the common opening before DFND."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import paired_recess_reference as pair
from devtools.benchlab import terminal_reference as end
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, approaches, fixture
from devtools.reference_validator.verify.geometry import segment_is_free


@pytest.mark.parametrize('probe', PROBES)
def test_mirror_covers_the_full_input_and_both_routes(probe):
    model = fixture('paired', probe)
    mirror = pair.reflection(model)
    assert len(mirror) == 232
    assert all(
        mirror[j] == i and model.atoms[j].center == pair.flip(model.atoms[i].center)
        for i, j in mirror.items()
    )
    right, left = approaches('paired')
    assert left == list(map(pair.flip, right))
    pts = pair.positions()
    for side, route in [('left', left), ('right', right)]:
        assert pts[side + '_recess'] == route[-1]
        assert pts[side + '_neck'] == route[2]
        assert all(segment_is_free(model, p, q) for p, q in zip(route, route[1:])) == (
            probe < H / 2
        )
    for k in ('west', 'east', 'middle'):
        assert segment_is_free(model, pts[k], pts['exit_' + k])
    assert segment_is_free(model, pts['west'], pts['east'])


@pytest.mark.parametrize(
    'site', [(-4, 0, -2), (-5, 2, -1), (0, 2, 0), (2, 2, 0), (-7, 0, -1)]
)
def test_a_broken_neck_wall_or_hull_invalidates_transfer(site):
    model = fixture('paired', PROBES[0])
    p = tuple(q * H for q in site)
    for excluded in ({p}, {p, pair.flip(p)}):
        with pytest.raises(ValueError):
            pair.reflection(
                replace(
                    model,
                    atoms=tuple(a for a in model.atoms if a.center not in excluded),
                )
            )


def test_reflection_alone_does_not_certify_the_control():
    model = fixture('paired', PROBES[0])
    atoms = tuple(
        replace(a, radius=H) if abs(a.center[0]) == 4 * H else a for a in model.atoms
    )
    with pytest.raises(ValueError):
        pair.reflection(replace(model, atoms=atoms))


@pytest.mark.parametrize('probe', PROBES[:2])
def test_equal_truncated_inputs_bind_the_old_reference(probe):
    model = fixture('paired', probe)
    source = end.read(probe)
    for k in end.PLANES:
        original = source['slices'][k]['distal']
        row = pair.distal(model, k, original)
        assert row['volume_nm3'] == original['volume_nm3']
        assert row['source_model'] == original['model_sha256']
        assert end.area(probe, k).lower > 0
        with pytest.raises(ValueError):
            pair.distal(model, k, dict(original, model_sha256='unrelated'))


@pytest.mark.parametrize('probe', PROBES)
def test_inventory_retains_both_ends_and_one_original_opening(probe):
    record = pair.read(probe)
    full = record['full']
    opened = probe < H / 2
    assert full['regions'] == (1 if opened else 3)
    assert full['openings'] == 1
    positions = full['locations']
    middle = positions['middle']['region']
    left, right = [positions[s + '_recess']['region'] for s in pair.SIDES]
    assert all(i is not None for i in (left, middle, right))
    assert len({left, middle, right}) == full['regions']
    assert list(full['incidence'][middle]) == [positions['exit_middle']['opening']]
    assert all(positions[s + '_neck']['free'] == opened for s in pair.SIDES)
    cuts = record['slices']
    assert set(cuts) == (set(end.PLANES) if opened else {'neck'})
    for name, cut in cuts.items():
        w = cut['wall_atoms']
        for side in pair.SIDES:
            assert not set(w[side]['recess']) - set(
                w['right' if side == 'left' else 'left']['course']
            )
        if opened:
            assert (
                cut['distal']['volume_nm3']
                == end.read(probe)['slices'][name]['distal']['volume_nm3']
            )
            assert F(full['volume_nm3'][0]) > 2 * F(cut['distal']['volume_nm3'][1])
        else:
            volumes = {
                r['id']: list(map(F, r['volume_nm3'])) for r in full['components']
            }
            assert max(volumes[left][0], volumes[right][0]) <= min(
                volumes[left][1], volumes[right][1]
            )
            assert full['incidence'][left] == full['incidence'][right] == []
