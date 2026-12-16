"""Independent checks for the physical openings and direct exits of both lattices."""

import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product

import pytest

from devtools.benchlab import lattice_exposure as study
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS
from devtools.benchlab.local_exit_reference import STUDIES, model_for, nm, receipt
from devtools.benchlab.local_moments import _load
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_study import agree as agree_shape
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval, _pi, _sqrt
from devtools.reference_validator.verify.edge_volume import _angle
from devtools.reference_validator.verify.geometry import (
    _squared,
    point_is_free,
    segment_is_free,
)
from topomt.dfnd import available_dfnd_backends

OBSERVATIONS = {
    (study.REGULAR, 0.4): (
        'perfect_04',
        'bb191ba2c81f9f164a72041994bfcf2964b76b6ce3948c5bd9855e0f0855fc28',
    ),
    (study.DISPLACED, 0.4): (
        'jittered_04',
        'f9a2f1ed99e66265729d66c949ccd4711d75dee02f8354ed1fecc04c6294616b',
    ),
    (study.REGULAR, 1.4): (
        'perfect_14',
        'b008ca09bc9772cbb68fe90937cb65d60fd84c2167e028fec2df87c53844c63c',
    ),
    (study.DISPLACED, 1.4): (
        'jittered_14',
        '90acf7bb548b22af7930a73c80b8b72a995b3791ecc4d5fbc2ee4ee1fa6a7479',
    ),
}


def _area(pair):
    value = _Interval(*map(F, pair))
    assert value.lower > 0 and value.upper - value.lower <= F(1, 10**12)
    return value


def _areas(rows):
    return _sum(_area(a) for a in rows.values())


def test_sector_cut_keeps_true_area_and_diagonal_face():
    # Translated triangle on x=1, bisected by y+z=0 in relative coordinates.
    c = study.ORIGIN
    offsets: list[tuple[int, int, F | int]] = [(1, -1, 0), (1, 1, 0), (1, 0, F(-1, 2))]
    triangle = [tuple(q + d for q, d in zip(c, v, strict=True)) for v in offsets]
    areas = study._sectors([(triangle, c, F(0))])
    assert areas.keys() == {'+x', 'diagonal'}
    assert agree(areas['diagonal'], _exact(F(1, 6)))
    assert agree(areas['+x'], _exact(F(1, 3)))


def test_octant_volume_and_rejection_of_unproven_escape():
    model = model_for(study.REGULAR, 0.4)
    # Inclusion-exclusion above the three upper cuts of a simplex.
    low = F('-0.4')
    hi = max(atom.center[0] for atom in model.atoms)
    intercept = max(sum(atom.center) for atom in model.atoms) - 3 * low
    expected = (intercept**3 - 3 * (intercept - hi + low) ** 3) / 6
    assert study._direct_volume(model) == expected
    with pytest.raises(ValueError, match='octant'):
        study._direct_volume(replace(model, probe=F('0.25')))


def _archive(case, radius):
    suffix, expected = OBSERVATIONS[case, radius]
    raw = (STUDIES / study.DISPLACED / f'lattice_{suffix}_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == expected
    return json.loads(gzip.decompress(raw))


@pytest.mark.parametrize(
    'case,volume_A3,percent',
    [(study.REGULAR, '1032.998', '73.31'), (study.DISPLACED, '1058.382', '73.76')],
)
def test_small_probe_direct_volume_extends_toward_grids(case, volume_A3, percent):
    model = model_for(case, 0.4)
    row = _archive(case, 0.4)
    assert model.digest == row['source']['model']
    volume = study._direct_volume(model, cut=nm(-5.4))
    assert F(row['source']['direct_nm3']) < volume
    assert F(volume_A3) < 1000 * volume < F(volume_A3) + F('0.001')
    free = _load(row['moments'])[0]
    assert (
        F(percent) * free.upper < 100 * volume < (F(percent) + F('0.01')) * free.lower
    )
    # The original transect covered only 0.4 Å. Receive the larger
    # probe from the full reference before checking the tighter cut.
    ref = receipt(case)
    large = next(p for p in ref['profiles'] if p['probe_angstroms'] == 1.4)
    large_model = catalog_hull_model(PDBS[case], ref, large)
    with pytest.raises(ValueError, match='octant'):
        study._direct_volume(large_model, cut=nm(-5.4))
    with pytest.raises(ValueError, match='reference point'):
        study._direct_volume(model, cut=nm(0))


def _interior(planes, point):
    return all(
        sum(x * n for x, n in zip(point, plane[:3], strict=True)) < plane[3]
        for plane in planes
    )


def _check_lateral_walls(model, axis, i, j, start):
    # The entire prism is inside the hull. Each half of each lateral
    # rectangle lies inside one expanded ball by convexity.
    axial = (nm(-7.75), nm(-6.9))
    assert start[axis] < axial[0] and axial[1] - axial[0] > 2 * model.probe
    grid = tuple(map(nm, (-4.5, -1, 2.5)))
    spans: list[tuple[F, ...]] = [grid[i - 2 : i], grid[j - 2 : j]]
    spans.insert(axis, axial)
    planes = domain_planes(model)
    assert all(_interior(planes, p) for p in product(*spans))
    for k, (lo, hi) in enumerate(spans):
        if k == axis:
            continue
        assert lo < start[k] < hi
        across = 3 - axis - k
        left, right = spans[across]
        mid = (left + right) / 2
        for edge, half in product((lo, hi), ((left, mid), (mid, right))):
            bounds = list(spans)
            bounds[k] = (edge,)
            bounds[across] = half
            corners = list(product(*bounds))
            assert any(
                all(
                    _squared(p, a.center) < (a.radius + model.probe) ** 2
                    for p in corners
                )
                for a in model.atoms
            )


@pytest.mark.parametrize('case', [study.REGULAR, study.DISPLACED])
def test_inner_windows_have_local_walls_then_lateral_links(case):
    model = model_for(case, 0.4)
    source = _archive(case, 0.4)['source']
    assert source['model'] == model.digest
    for axis, label in enumerate('xyz'):
        direction = study.SECTORS['+' + label]
        across = {}
        for i, j in product((2, 3), repeat=2):
            window = source['openings'][f'negative_{label}_{i}_{j}']
            start = tuple(map(F, window['witness_nm']))
            _check_lateral_walls(model, axis, i, j, start)
            # Continue into the direct-exit volume along this same line.
            q = along(start, direction, nm(-5.4) - start[axis])
            assert min(q) == nm(-5.4) and _interior(domain_planes(model), q)
            reverse = study.SECTORS['-' + label]
            assert along(q, reverse, hull_distance(model, q, reverse)) == start
            end = along(q, direction, hull_distance(model, q, direction))
            assert segment_is_free(model, start, end)
            across[i, j] = along(start, direction, nm(-5.75) - start[axis])
        for index in (2, 3):
            assert segment_is_free(model, across[index, 2], across[index, 3])
            assert segment_is_free(model, across[2, index], across[3, index])


def _window(width, height, radius):
    # Four quarter disks. Each opposite pair of edges restores one lens.
    def lens(s):
        chord = _sqrt(4 * radius**2 - s**2, 256)
        return (
            _exact(2 * radius**2) * _angle(chord / _exact(s), 256)
            - _exact(s / 2) * chord
        )

    assert max(width, height) ** 2 < 4 * radius**2 < width**2 + height**2
    return (
        _exact(width * height)
        - _pi(60) * _exact(radius**2)
        + lens(width)
        + lens(height)
    )


@pytest.mark.parametrize('case', [study.REGULAR, study.DISPLACED])
def test_large_probe_uses_complete_reference(case):
    _, _, source = study.receive(case, 1.4, 'python')
    assert source['family'] == 'pocket'
    assert source['openings'].keys() == {'shared'}
    assert source['openings']['shared']['mouth'] is not None


def test_regular_windows_against_corner_disks():
    model = model_for(study.REGULAR, 0.4)
    axes = [
        sorted(set(axis)) for axis in zip(*(a.center for a in model.atoms), strict=True)
    ]
    assert axes[0] == axes[1] == axes[2]
    grid = axes[0]
    r = model.atoms[0].radius + model.probe
    assert r < min(x - y for x, y in zip(grid[1:], grid[:-1], strict=True))
    _, data, source = study.receive(study.REGULAR, 0.4, 'python')
    apertures = study._areas(model, data.dfn.region_graph)
    for key, record in source['openings'].items():
        if key == 'shared':
            continue
        u, v = map(int, key.split('_')[-2:])
        expected = _window(grid[u] - grid[u - 1], grid[v] - grid[v - 1], r)
        actual = apertures[record['id']]
        assert agree(actual['total'], expected)
        assert actual['sectors'].keys() == {'-' + key.split('_')[1]}


def test_displaced_opening_survives_covered_center_on_received_hull():
    model = model_for(study.DISPLACED, 0.4)
    profile = receipt(study.DISPLACED)['profiles'][0]
    covered = []
    for name in profile['cube_lattice_windows']:
        _, axis, i, j = name.split('_')
        p = [F('-0.625') + (int(k) - 1) * F('0.35') for k in (i, j)]
        # For an outer square the line can start beyond the oblique face.
        # Use an interior point on the same line to reach the negative side.
        p.insert('xyz'.index(axis), F('-0.6'))
        direction = study.SECTORS['-' + axis]
        center = along(tuple(p), direction, hull_distance(model, tuple(p), direction))
        if not point_is_free(model, center):
            covered.append(name)
    assert 48 - len(covered) == profile['free_nominal_window_centers']
    assert covered == ['negative_x_4_1']


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case,radius', OBSERVATIONS)
def test_replay_lattice_ownership_and_geometry(case, radius, backend):
    record = _archive(case, radius)
    assert record['protocol'] == study.PROTOCOL
    assert {'dfnd', 'component_analysis', 'geometry'} <= {
        r['context']['method'] for r in record['scientific_attribution']['references']
    }
    model, data, source = study.receive(case, radius, backend)
    assert record['source'] == source
    parents = source['openings']
    assert parents.keys() == record['openings'].keys()
    assert len(parents) == (49 if radius == 0.4 else 1)
    assert sum(o['mouth'] is not None for o in parents.values()) == (
        0 if source['family'] == 'percolating' else len(parents)
    )
    moments = _load(record['moments'])
    assert 0 < F(source['direct_nm3']) < moments[0].lower
    observed = study.observation(model, data, moments, component=source['component'])
    agree_shape([record['shape'], observed['shape']])
    assert agree(
        _Interval(*map(F, record['shape']['ratio'])),
        _Interval(*map(F, observed['shape']['ratio'])),
    )
    assert record['location'] == observed['location']
    assert agree(_area(record['wall']), _areas(record['atoms']))
    assert set(map(int, record['atoms'])) <= {a.source_id for a in model.atoms}
    openings = record['openings']
    for name, item in openings.items():
        assert sorted(map(int, item['patches'])) == sorted(parents[name]['patches'])
        assert agree(_area(item['total']), _areas(item['patches']))
        assert agree(_area(item['total']), _areas(item['sectors']))
        assert item['sectors'].keys() == (
            {'+x', '+y', '+z', 'diagonal'}
            if name == 'shared'
            else {'-' + name.split('_')[1]}
        )
    total = _area(record['hull'])
    assert agree(total, _sum(_area(item['total']) for item in openings.values()))
    assert _area(openings['shared']['total']).lower > total.upper / 2
