"""Check the interpretation of residue scores on a fixed synthetic wall."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab.chamber_polarity import _observe, _profiles
from devtools.benchlab.two_chamber_tube import CASE


@pytest.fixture(scope='module')
def controls():
    return {case: _profiles(case) for case in ('original', 'offset', 'buried')}


def _strict_order(a, b, weight):
    assert a['mean'][weight][1] < b['mean'][weight][0]


def test_polarity_scale_changes_order_at_fixed_support(controls):
    profiles = controls['original']
    low, high = _observe(profiles, ('ASP', 'ALA', 'ARG'), 'zimmerman')
    a, b = _observe(profiles, ('ASP', 'ALA', 'ARG'), 'grantham')
    for weight in ('count', 'wall', 'contact'):
        _strict_order(low, high, weight)
        _strict_order(b, a, weight)
    assert low['composition']['source_id'] == a['composition']['source_id']
    assert low['composition']['coverage']['wall']['value'] == 1
    assert low['mean']['count'] == (F('24.85'),) * 2
    assert high['mean']['count'] == (F(26),) * 2


def test_weighting_changes_order_and_recovers_independent_wall_integrals(controls):
    content = (CASE / 'chamber_atom_roles_v1.json.gz').read_bytes()
    assert sha256(content).hexdigest() == (
        'cfd7ca9634967dadc059c3d6dba92580501149a4314cfd178075571f0e1b83bf'
    )
    for case in json.loads(gzip.decompress(content))['cases']:
        pair = _observe(controls[case['case']], ('HIS', 'ALA', 'ARG'), 'zimmerman')
        left, right = pair
        _strict_order(left, right, 'count')
        for weight in ('wall', 'contact'):
            if case['case'] == 'offset':
                _strict_order(right, left, weight)
            else:
                _strict_order(left, right, weight)
        for chamber, row in zip(case['chambers'], pair, strict=True):
            atoms = chamber['wall_atom_indices']
            assert sorted(row['composition']['atoms']) == atoms
            for weight in ('wall', 'contact'):
                total = [F(0), F(0)]
                weighted = [F(0), F(0)]
                for atom in atoms:
                    score = (F('51.6'), F(0), F(52))[atom // 4]
                    radius = F(5, 16) if 4 <= atom < 8 else F(1, 4)
                    factor = (radius / (radius + F(case['probe_nm']))) ** 2
                    bounds = chamber['atoms'][str(atom)]['reference_wall_nm2']
                    for j, bound in enumerate(bounds):
                        area = F(bound) * (factor if weight == 'contact' else 1)
                        total[j] += area
                        weighted[j] += score * area
                lo, hi = row['mean'][weight]
                assert lo <= weighted[0] / total[1] <= weighted[1] / total[0] <= hi
                assert hi - lo < F(1, 10**12)


@pytest.mark.parametrize('missing', ['DUM', 'X', 'dum'])
def test_missing_middle_ring_is_distinct_from_a_valid_zero(controls, missing):
    profiles = controls['original']
    rows = _observe(profiles, ('GLY', missing, 'ARG'), 'zimmerman')
    assert rows[0]['mean']['wall'] == (0, 0)
    for row in rows:
        record = row['composition']
        assert record['unknown']['atom_indices'] == (4, 5, 6, 7)
        assert record['coverage']['wall']['value'] == pytest.approx(
            0.55644, abs=0.00001
        )
    empty, _ = _observe(profiles, ('X', 'DUM', 'ARG'), 'zimmerman')
    assert all(interval is None for interval in empty['mean'].values())
    unknown = _observe(profiles, ('X', 'DUM', 'X'), 'grantham')
    assert all(row['composition']['known']['count'] == 0 for row in unknown)
