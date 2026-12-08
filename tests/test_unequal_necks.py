"""Entrance-specific access on the asymmetric four-ring BenchLab control."""

import json
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product

import pytest

from devtools.benchlab import unequal_necks as study
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import get_attribution
from topomt.dfnd import available_dfnd_backends


def test_frozen_rings_control_sides_and_axial_necks():
    source = study.read_input()
    assert sha256((study.CASE / 'input_v1.json').read_bytes()).hexdigest() == (
        'ff4ab2037c8bcd7ece13b2e36200eac39cbfb746aa6f8664fed2b39f3551fa24'
    )
    s = Fraction(3, 8)
    x = [Fraction(i, 32) for i in (-21, -9, 9, 21)]
    radii = tuple(Fraction(i, 64) for i in (16, 19, 22, 16))
    for probe, expected in zip(
        source['probe_radii_nm'], source['full_hull_predictions'], strict=True
    ):
        model = study.model_at(probe)
        assert [a.center for a in model.atoms] == list(product(x, (-s, s), (-s, s)))
        assert [a.radius for a in model.atoms] == [r for r in radii for _ in range(4)]
        for i, (left, right) in enumerate(pairwise(x)):
            assert (min(radii[i : i + 2]) + model.probe) ** 2 > s * s + (
                (right - left) / 2
            ) ** 2
        gates = [
            name
            for i, name in ((1, 'left'), (2, 'right'))
            if (radii[i] + model.probe) ** 2 < 2 * s * s
        ]
        assert gates == expected['open_necks']
        assert (radii[0] + model.probe) ** 2 < 2 * s * s
        for section in source['sections']:
            for name, end in source['mouth_points'].items():
                path = segment_is_free(
                    model,
                    tuple(map(Fraction, section['anchor_nm'])),
                    tuple(map(Fraction, end)),
                )
                assert path is (section['name'] in expected[f'reachable_from_{name}'])


def test_other_rings_are_strictly_clear_at_each_exact_ring_threshold():
    model = study.model_at(0.236)
    rings = {a.center[0]: a.radius for a in model.atoms}
    s = abs(model.atoms[0].center[1])
    for x, own in rings.items():
        for other_x, other in rings.items():
            if other_x == x or other <= own:
                continue
            # At r = sqrt(2)*s - own, compare squared distances to a
            # larger ring. The strict margin is positive exactly when
            # dx² - delta² exceeds 2*sqrt(2)*s*delta.
            delta = other - own
            margin = (x - other_x) ** 2 - delta**2
            assert margin > 0 and margin**2 > 8 * s * s * delta**2


@pytest.mark.parametrize('index', range(4))
def test_independent_receipts_and_each_spatial_volume(index):
    source = study.read_input()
    probe = source['probe_radii_nm'][index]
    expected = source['full_hull_predictions'][index]
    record = json.loads((study.CASE / 'reference_v1.json').read_bytes())
    assert record['input_sha256'] == study.model_at(probe).source_sha256
    actual = study.reference_profile(probe)
    assert actual == record['profiles'][index]
    assert actual['n_regions'] == expected['regions']
    assert actual['n_openings'] == 2
    assert len(set(actual['end_openings'].values())) == 2
    assert None not in actual['end_openings'].values()
    for section in source['sections']:
        name = section['name']
        lo, hi = map(Fraction, actual['sections'][name]['fit_nm3'])
        assert 0 < lo <= hi and hi - lo <= lo * Fraction(1, 2**24)
        assert actual['sections'][name]['ends'] == [
            end
            for end in ('left', 'right')
            if name in expected[f'reachable_from_{end}']
        ]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_volume_and_first_access_by_entrance(backend):
    from devtools.benchlab.unequal_necks_dfnd import observe

    ref = json.loads((study.CASE / 'reference_v1.json').read_bytes())
    observed = observe(backend=backend)
    saved = json.loads((study.CASE / 'observations_v1.json').read_bytes())
    assert (
        get_attribution(observed)['status']
        == get_attribution(saved)['status']
        == 'recorded'
    )
    for key in ('input_sha256', 'profiles', 'first_access', 'gains'):
        assert observed[key] == saved[key]
    source = study.read_input()
    for native, exact in zip(observed['profiles'], ref['profiles'], strict=True):
        assert (native['n_regions'], native['n_openings']) == (exact['n_regions'], 2)
        assert native['model_sha256'] == exact['model_sha256']
        assert len({end['opening'] for end in native['ends'].values()}) == 2
        for section, row in native['sections'].items():
            bound = exact['sections'][section]['fit_nm3']
            assert [
                end
                for end, witness in native['ends'].items()
                if witness['region'] == native['anchor_regions'][section]
            ] == exact['sections'][section]['ends']
            for key in ('fit', 'left', 'right'):
                expected = (
                    bound
                    if key == 'fit' or key in exact['sections'][section]['ends']
                    else ('0', '0')
                )
                a, b = map(Fraction, row[key])
                c, d = map(Fraction, expected)
                assert max(a, c) <= min(b, d)
                assert 0 <= a <= b and b - a <= a * Fraction(
                    source['requested_relative_width']
                )
                if key != 'fit':
                    assert (a > 0) == (key in exact['sections'][section]['ends'])
    for changes, (larger, smaller) in zip(
        observed['gains'], pairwise(ref['profiles']), strict=True
    ):
        for name, targets in changes.items():
            high = larger['sections'][name]
            low = smaller['sections'][name]
            a, b = map(Fraction, high['fit_nm3'])
            c, d = map(Fraction, low['fit_nm3'])
            for end, gains in targets.items():
                became_connected = end in low['ends'] and end not in high['ends']
                expected = {
                    'newly_connected': (a, b) if became_connected else (0, 0),
                    'newly_habitable': (c - b, d - a) if end in low['ends'] else (0, 0),
                }
                for key, (lo, hi) in expected.items():
                    left, right = map(Fraction, gains[key])
                    assert max(lo, left) <= min(hi, right)
                    assert 0 <= left <= right and right - left <= left * Fraction(
                        source['requested_relative_width']
                    )
    for half in ('chamber_left', 'chamber_right'):
        assert observed['first_access'][half] == {
            'left': [0.232, 0.236],
            'right': [0.184, 0.188],
        }
        for index, end in ((0, 'left'), (2, 'right')):
            gain = observed['gains'][index][half][end]
            assert Fraction(gain['newly_connected'][0]) > 0
            assert Fraction(gain['newly_habitable'][0]) > 0
    assert observed['first_access']['left_vestibule'] == {
        'left': [0.236, None],
        'right': [0.184, 0.188],
    }
    assert observed['first_access']['right_vestibule'] == {
        'left': [0.184, 0.188],
        'right': [0.236, None],
    }
