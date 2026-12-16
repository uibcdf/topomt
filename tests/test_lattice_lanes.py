"""Separate a necessary crossing from each of four avoidable lanes."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations

import pytest

from devtools.benchlab import lattice_lanes as study
from devtools.benchlab.corridor_bins import partition
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.simple_cubic_lattice import model_at
from devtools.benchlab.wall_sections import _interval
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from devtools.reference_validator.verify.edge_volume import _angle

D, B, R, H = F(1, 2), F(1, 4), F(5, 16), F(3, 16)


def _box(lo, hi):
    return Box(point([lo, -D, -D]), point([hi, D, D]))


def test_partitions_must_cover_without_overlap_even_for_equal_total_volume():
    model = model_at(3)
    data = native_data(model, backend='python')
    with pytest.raises(ValueError, match='overlap'):
        partition(model, data, {'left': _box(-D, B), 'right': _box(0, B)})
    with pytest.raises(ValueError, match='cover'):
        partition(model, data, {'left': _box(-D, 0)})
    with pytest.raises(ValueError, match='outside'):
        partition(model, data, {'all': _box(0, 2 * D)})
    sealed = model_at(4)
    with pytest.raises(ValueError, match='one finite'):
        partition(sealed, native_data(sealed, backend='python'), {'all': _box(-D, D)})


def test_original_hull_only_and_support_by_atom():
    model = model_at(3)
    rows = partition(model, native_data(model, backend='python'), study.boxes())
    assert len(rows) == 6
    pi = _pi(60)
    t = R - B
    cap = pi * _exact(t**2 * (R - t / 3))
    zone = pi * _exact(2 * (R**2 * H - H**3 / 3))
    volume = _exact(2 * H * D**2) - zone + _exact(4) * cap
    wall = pi * _exact(4 * R * (H - 2 * t))
    window = (
        _exact(D**2 - 4 * B * H)
        - pi * _exact(R**2)
        + _exact(4 * R**2) * _angle(_exact(H / B), 256)
    )
    for lane, row in rows.items():
        if lane in ('left', 'right'):
            assert agree(row['hull'], _exact(12) * window)
            continue
        assert row['hull'] == _exact(0)
        assert agree(row['volume'], volume) and agree(row['wall'], wall)
        y, z = study.LANES[lane]
        assert set(row['walls']) == {
            atom.source_id
            for atom in model.atoms
            if atom.center[0] == 0
            and abs(atom.center[1] - y) == abs(atom.center[2] - z) == B
        }
        assert row['walls'].keys() == row['patches'].keys()
        assert all(agree(part * _exact(4), wall) for part in row['walls'].values())
    whole = _exact(8) * (_exact(D**3) - pi * _exact(4 * R**3 / 3) + _exact(6) * cap)
    assert agree(_sum(r['volume'] for r in rows.values()), whole)
    assert agree(
        _sum(r['wall'] for r in rows.values()), pi * _exact(8 * (4 * R**2 - 12 * R * t))
    )


def test_exact_slab_partition_changes_only_above_tangency():
    for n, count in [(5, 4), (6, 4), (7, 1)]:
        result = study.slab(model_at(3), F(n, 32))
        assert result['components'] == count
        assert len(set(result['owner_by_lane'].values())) == count
        assert len(result['owner_by_lane']) == 4


@pytest.fixture(scope='module')
def record():
    return study.profile()


def test_same_endpoints_allow_every_single_lane_to_be_bypassed(record):
    assert record['family'] == 'percolating'
    assert len(record['openings']) == len(set(record['openings'])) == 2
    lanes = record['lanes']
    assert len(lanes) == 4
    for key, route in lanes.items():
        assert route['component'] == record['component_id']
        assert route['openings'] == record['openings']
        metrics = route['metrics']
        assert metrics['points_nm'][0] == ['-1/2', '1/4', '1/4']
        assert metrics['points_nm'][-1] == ['1/2', '1/4', '1/4']
        assert metrics['clear'] and all(metrics['segments_clear'])
        extra = key.count('-')
        assert agree(_interval(metrics['length_nm']), _exact(1 + extra))
        assert agree(_interval(metrics['margin_nm']), _sqrt(2 * B**2, 256) - _exact(R))
        visits = route['visits']
        assert [v['bin'] for v in visits] == ['left', key, 'right']
        start, stop = map(F, visits[1]['arc_nm'])
        assert start == D - H + extra * D and stop == start + 2 * H
    assert len(record['cuts']) == 16
    for n in range(5):
        for closed in combinations(sorted(lanes), n):
            row = next(c for c in record['cuts'] if c['closed'] == list(closed))
            assert row['bypasses'] == sorted(lanes.keys() - set(closed))
            assert row['separates'] == (n == 4)


def test_omitted_witness_cannot_certify_a_cut():
    # A single supplied path gives no information about the other lanes.
    rows = study._cuts({'path': {'++'}})
    assert len(rows) == 16
    for row in rows:
        if len(row['closed']) == 4:
            assert row['separates'] is True
        elif '++' in row['closed']:
            assert row['separates'] is None
        else:
            assert row['separates'] is False and row['bypasses'] == ['path']


def test_incomplete_or_ambiguous_arc_allocations_are_rejected():
    model = model_at(3)
    with pytest.raises(ValueError, match='axis-aligned'):
        study._visits(model, [(-D, B, B), (D, -B, B)], study.boxes())
    with pytest.raises(ArithmeticError, match='ambiguous'):
        study._visits(
            model, [(-D, B, B), (D, B, B)], {'a': _box(-D, B), 'b': _box(0, D)}
        )
    with pytest.raises(ArithmeticError, match='Incomplete path'):
        study._visits(model, [(-D, B, B), (D, B, B)], {'a': _box(-D, B)})


def test_wall_identity_matters_even_when_total_area_is_conserved():
    row = dict(volume=_exact(1), wall=_exact(1), hull=_exact(0), walls={13: _exact(1)})
    with pytest.raises(ArithmeticError, match='source atom'):
        study._check_sum(row, [dict(row, walls={14: _exact(1)})])


def test_saved_profiles_preserve_geometry_and_physical_decisions(record):
    raw = (study.CASE / 'lanes_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '199c34fed82d405d949f1f4e2a28da80d50a65715057b257eba4d9b263a1f2f3'
    )
    saved = json.loads(gzip.decompress(raw))
    for key in (
        'input_sha256',
        'protocol_sha256',
        'model',
        'probe_nm',
        'family',
        'bins',
        'refinements',
        'cuts',
    ):
        assert saved[key] == record[key]
    for snapshot in (saved, record):
        assert [s['components'] for s in snapshot['slabs']] == [4, 4, 1]
        assert len(set(snapshot['openings'])) == 2
        for route in snapshot['lanes'].values():
            assert route['openings'] == snapshot['openings']
            assert route['component'] == snapshot['component_id']
    for name, route in record['lanes'].items():
        for field in ('visits', 'metrics'):
            assert saved['lanes'][name][field] == route[field]


def test_refining_one_lane_leaves_the_approaches_and_every_wall_share_unchanged(record):
    result = record
    assert result['model'] == model_at(3).digest
    assert len(result['bins']) == 6
    assert set(result['refinements']) == {'0', '1/16'}
    for refined in result['refinements'].values():
        assert len(refined) == 10
        for k, row in result['bins'].items():
            if k in ('left', 'right'):
                assert row == refined[k]
                continue
            pieces = [refined[f'{k}/{j}'] for j in range(2)]
            for field in ('volume', 'hull', 'wall'):
                assert agree(
                    _sum(_interval(p[field]) for p in pieces), _interval(row[field])
                )
            for site, area in row['walls'].items():
                assert agree(
                    _sum(_interval(p['walls'][site]) for p in pieces), _interval(area)
                )
    with pytest.raises(ValueError, match='inside'):
        study.boxes(H)
