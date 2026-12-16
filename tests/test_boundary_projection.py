"""Check projections of a prism against analytic shadows and exact sight lines."""

from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from math import inf, nextafter

import numpy as np
import pytest

from devtools.benchlab import boundary_projection as study
from devtools.benchlab import directional_study as survey
from devtools.benchlab import square_window_reference as prism
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.local_exit_reference import TUBE, model_for
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _interval, _prepare
from devtools.reference_validator.verify._interval import _exact, _pi


@pytest.fixture(scope='module')
def saved():
    raw = _read(
        prism.CASE / 'directions_v1.json.gz',
        '10dd74a1284abff1b56046e8490c44e83fbf776e431ab965ef31e7cc14ebb1c0',
    )
    assert (
        raw['protocol_sha256']
        == survey.PROTOCOL
        == sha256((prism.CASE / 'directions_protocol.md').read_bytes()).hexdigest()
    )
    assert raw['fractions_sha256'] == survey.FRACTIONS
    assert raw['shell'] == survey.shell_views()
    assert [r['origin']['exits'] for r in raw['shell']] == [58, 0]
    return raw['profiles']


def test_orientation_cannot_locate_a_gap_and_a_centroid_can_follow_it(saved):
    assert set(saved) == set(survey.CASES)
    replay = survey.measure('extension_4')
    for field in ('projected', 'centroid', 'stations', 'model_sha256'):
        assert saved['extension_4'][field] == replay[field]
    left, center = (saved[k] for k in survey.PAIR)
    for key in ('x', 'y', 'z', 'xyz'):
        for field in ('wall_nm2', 'hull_nm2', 'fraction'):
            assert agree(
                _interval(left['projected'][key][field]),
                _interval(center['projected'][key][field]),
            )
    assert left['stations'][0]['exits'] == 200
    assert center['stations'][0]['exits'] == 5440
    assert left['centroid']['exits'] == 5376
    for row in saved.values():
        assert {'geometry', 'dfnd'} <= {
            r['context']['method'] for r in row['scientific_attribution']['references']
        }
        for v in [row['centroid'], *row['stations']]:
            assert len(v['map']) == 64 and all(len(line) == 128 for line in v['map'])
            assert v['exits'] == sum(line.count('1') for line in v['map'])


def test_positive_tube_cones_despite_two_empty_sample_grids(saved):
    row = saved[TUBE]
    v = row['centroid']
    assert v['axes'] == ['+z', '-z'] and v['exits'] == v['coarse_exits'] == 0
    # Rebuild the one-ULP larger atomic radii used by the public reader.
    model = model_for(TUBE, 1.4)
    model = replace(
        model,
        atoms=tuple(
            replace(a, radius=F(nextafter(float(a.radius), inf))) for a in model.atoms
        ),
    )
    assert model.digest == row['model_sha256']
    p = tuple(map(F, v['point_nm']))
    # A cylinder of radius 0.001 Å clears all balls out to both end faces.
    # Any direction of transverse slope below 1/11000 stays inside it.
    for a in model.atoms:
        assert abs(p[2] - a.center[2]) < F('1.1')
        assert (
            sum((a.center[i] - p[i]) ** 2 for i in (0, 1))
            > (model.probe + a.radius + F('0.0001')) ** 2
        )


def test_well_and_groove_share_upward_exits_but_differ_in_wall_orientation(saved):
    ratios = []
    for case in (survey.single_opening.WELL, survey.GROOVE):
        row = saved[case]
        assert len(row['stations']) == 7
        assert all(v['axes'] == ['+z'] for v in row['stations'])
        p = row['projected']
        z = _interval(p['z']['fraction'])
        assert F('0.509') < z.lower <= z.upper < F('0.510')
        ratios.append(_interval(p['y']['wall_nm2']) / _interval(p['x']['wall_nm2']))
    assert ratios[0].upper < F('1.01') and ratios[1].lower > F('1.8')


def test_balance_alone_misses_six_distinct_poles():
    sphere = np.vstack((np.eye(3), -np.eye(3)))
    poles = study.angular_pattern(sphere)
    assert poles == pytest.approx((0, 0, (7 / 12) ** 0.5))
    assert study.angular_pattern(sphere[[2, 5]]) == pytest.approx((0, 1, 1))
    assert study.angular_pattern(sphere[[2]]) == pytest.approx((1, 1, 1))
    assert study.angular_pattern(sphere[[2, 5]], [3, 1]) == pytest.approx((0.5, 1, 1))
    assert study.angular_pattern([]) is None
    with pytest.raises(ValueError):
        study.angular_pattern([[0, 0, 0]])
    with pytest.raises(ValueError):
        study.angular_pattern(sphere, [-1] * 6)


@pytest.mark.parametrize('c', [0, 0.5, 0.98, 1 - 0.154815543, 1 - 2 * 0.154815543])
def test_cap_and_opposite_caps_have_identical_even_moments(c):
    # Gauss quadrature in polar cosine, uniform in azimuth.
    z, weights = np.polynomial.legendre.leggauss(4)
    z = c + (1 - c) * (1 + z) / 2
    phi = np.arange(10) * np.pi / 5
    r = np.sqrt(1 - z**2)
    cart = (
        np.array(
            [
                np.outer(r, np.cos(phi)),
                np.outer(r, np.sin(phi)),
                np.outer(z, np.ones_like(phi)),
            ]
        )
        .reshape(3, -1)
        .T
    )
    w: np.ndarray = np.repeat(weights, len(phi))
    second = c * (1 + c) / 2
    fourth = abs(second * (7 * c**2 - 3) / 4)
    assert study.angular_pattern(cart, w) == pytest.approx(
        ((1 + c) / 2, second, fourth)
    )
    both = np.vstack((cart, -cart))
    assert study.angular_pattern(both, np.tile(w, 2)) == pytest.approx(
        (0, second, fourth)
    )


def test_patterns_from_the_saved_visibility_maps(saved):
    for name, row in saved.items():
        origin = row['centroid']
        directions = np.asarray(study._directions(len(origin['map'])))
        mask = np.array([list(line) for line in origin['map']]) == '1'
        pattern = study.angular_pattern(directions[mask])
        print(name, int(mask.sum()), pattern)
        if name == TUBE:
            assert pattern is None and origin['axes']
        elif name in (survey.single_opening.WELL, survey.GROOVE):
            assert pattern is not None and pattern[0] > 0.5
        elif name == 'central_gap':
            assert pattern is not None and pattern[0] < 1e-12 and pattern[1] > 0.25


@pytest.fixture(scope='module')
def short_walls():
    model = prism.model('extension_0')
    return model, _prepare(model, native_data(model, backend='python'))


def test_two_disjoint_end_layers_close_two_axial_silhouettes(short_walls):
    model, cells = short_walls
    a, _, length = model.atoms[-1].center
    radius = model.probe + model.atoms[0].radius
    axial = study.projection(model, cells, (0, 0, 1))
    transverse = study.projection(model, cells, (1, 0, 0))

    def total(row):
        return _interval(row['wall_nm2']) + _interval(row['hull_nm2'])

    assert agree(total(axial), _exact(8 * a * a))
    # Two x-facing silhouettes lose four quarter disks on each side.
    assert agree(
        total(transverse),
        _exact(4 * a * length) - _pi(50) * _exact(2 * (radius**2 - a**2)),
    )
    assert _interval(axial['hull_nm2']).lower > 0
    assert _interval(transverse['hull_nm2']).lower > _interval(axial['hull_nm2']).upper


def test_oblique_projection_is_even_and_independent_of_vector_length(short_walls):
    model, cells = short_walls
    left = study.projection(model, cells, (1, -2, 3))
    right = study.projection(model, cells, (-2, 4, -6))
    for k in ('wall_nm2', 'hull_nm2', 'fraction'):
        assert agree(_interval(left[k]), _interval(right[k]))
    with pytest.raises(ValueError, match='direction'):
        study.projection(model, cells, (0, 0, 0))


def test_midpoint_view_changes_when_the_gap_moves():
    p = (F(), F(), F(3, 4))
    left, center = (
        study.view(prism.model(k), p) for k in ('extension_4', 'central_gap')
    )
    assert left['axes'] == ['+z', '-z']
    assert len(center['axes']) == 6
    assert center['exits'] > left['exits']
    assert center['exits'] == sum(r.count('1') for r in center['map'])
    with pytest.raises(ValueError):
        study.view(prism.model('central_gap'), (F('0.17'), F('0.17'), F('0.01')))
