"""Check area against lost center volume through the first overlap transition."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations

import pytest
from pyunitwizard import QuantityRecord

from devtools.reference_validator.verify._interval import _exact, _Interval, _pi, _sqrt
from devtools.reference_validator.verify.corner_volume import _atan
from tests.test_dfnd_tetrahedron_study import INPUT
from tests.test_feature_center_volume import _bounds as volume_bounds
from tests.test_feature_opening_areas import _bounds as area_bounds
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result


def _network():
    blob = INPUT.read_bytes()
    assert (
        sha256(blob).hexdigest()
        == '8634f70afdaf21cb8388887f5f80ae73dc36ef4f043198a10b525a93ebde5ce3'
    )
    source = json.loads(blob)

    def read(field):
        return QuantityRecord.from_dict(source[field]).to_quantity(
            field=field, unit='nm'
        )

    return DelaunayFlowNetwork.from_coordinates_and_radii(
        read('coordinates'), read('atom_radii')
    )


def _integral(points, left, right):
    """Integrate the quadratic interpolant in the actual expanded radii."""

    def primitive(x, u, v):
        return x * (x * (x / _exact(3) - (u + v) / _exact(2)) + u * v)

    total = _exact(0)
    for i, (s, area) in enumerate(points):
        u, v = [x for j, (x, _) in enumerate(points) if j != i]
        weight = (primitive(right, u, v) - primitive(left, u, v)) / ((s - u) * (s - v))
        total += weight * area
    return total


def _balanced(residual):
    assert residual.lower <= 0 <= residual.upper
    assert residual.upper - residual.lower <= F(1, 10**12)


def test_public_volume_loss_and_wall_integral_across_pair_overlap():
    net = _network()
    coords = [tuple(map(F, row)) for row in net.atom_coords]
    (edge2,) = {
        sum((x - y) ** 2 for x, y in zip(a, b, strict=True))
        for a, b in combinations(coords, 2)
    }
    (radius,) = set(map(F, net.atom_radii))
    d = _sqrt(edge2 / 4, 256)
    theta = _atan(_sqrt(F(8), 256), 256)
    omega = _exact(3) * theta - _pi(100)
    samples, volumes, occupied = [], [], []
    for k in range(7, 13):
        query = DFNDQuery(probe_radius=k / 100, connectivity_policy='shared_faces')
        raw = net.get_topography(query=query, backend='python', workers=1, min_size=0)
        topo = _topography_from_dfnd_result(None, net, raw)
        (component,) = topo.dfnd.dfn.region_graph['components']
        (fid,) = [f.feature_id for f in topo.values() if f.feature_type != 'mouth']
        view = topo.get_feature_wall_areas(fid)
        roles = topo.get_feature_atom_contacts(fid)
        assert roles['wall'] == view['wall']
        assert roles['wall_atom_indices'] == [0, 1, 2, 3]
        center = topo.get_feature_center_volume(fid)
        s = _exact(radius + F(topo.dfnd.dfn.query.probe_radius))
        assert 3 * s.upper**2 < edge2
        if k <= 9:
            assert s.upper < d.lower and len(component['opening_ids']) == 1
            cap = _exact(0)
        else:
            assert s.lower > d.upper and len(component['opening_ids']) == 4
            cap = s - d
        each = omega * s.square() - _exact(3) * theta * s * cap
        assert set(view['atoms']) == {0, 1, 2, 3}
        for atom in roles['atoms'].values():
            lo, hi = area_bounds(atom['wall'])
            assert lo <= each.lower <= each.upper <= hi
        area = _Interval(*area_bounds(view['wall']))
        if k == 8:
            assert float(area.lower) * 100 == pytest.approx(13.78214, abs=5e-6)
        samples.append((s, area))
        volumes.append(_Interval(*volume_bounds(center)))
        sector = omega * s.square() * s / _exact(3)
        clipped = theta * cap.square() * (s - cap / _exact(3)) / _exact(2)
        occupied.append(_exact(4) * (sector - _exact(3) * clipped))

    for i, j in [(0, 2), (3, 5), (0, 5)]:
        lost = volumes[i] - volumes[j]
        left, right = samples[i][0], samples[j][0]
        integrated = _exact(0)
        if i == 0:
            integrated += _integral(samples[:3], left, right if j == 2 else d)
        if j == 5:
            integrated += _integral(samples[3:], left if i == 3 else d, right)
        _balanced(lost - integrated)
        _balanced(lost - (occupied[j] - occupied[i]))


def _angular_wall(s, half_edge2):
    """Return the total area and its continuous primitive after pair contact."""
    d = _sqrt(half_edge2, 256)
    y_max = _sqrt(F(1, 2), 256)
    phi_max = _atan(y_max, 256)
    end = _pi(96) / _exact(6)
    assert s**2 > half_edge2
    # Each vertex sector consists of six wedges. The nearest edge
    # controls the polar cutoff. The unburied azimuth starts at phi.
    y2 = 3 * s**2 / half_edge2 - 4
    if y2 >= F(1, 2):
        return _exact(0), _exact(4) * d * d * d * (phi_max + y_max / _exact(3))
    y2 = max(F(0), y2)
    y = _sqrt(y2, 256)
    phi = _atan(y, 256)
    arc = _atan(_sqrt(3 * y2 / (4 + y2), 256), 256)
    a = d * (phi_max - phi)
    b = end - arc
    wall = _exact(24) * (_exact(s) * a - _exact(s**2) * b)
    primitive = _exact(24) * (
        _exact(s**2 / 2) * a
        - _exact(s**3 / 3) * b
        + d * d * d * (_exact(F(1, 6)) * phi + _exact(F(1, 18)) * y)
    )
    return wall, primitive


def test_balance_through_loss_of_ocean_access_and_final_loss_of_fit():
    from tests.test_center_volume_balance import _volume

    net = _network()
    (radius,) = set(map(F, net.atom_radii))
    (half_edge2,) = {
        sum((F(x) - F(y)) ** 2 for x, y in zip(a, b, strict=True)) / 4
        for a, b in combinations(net.atom_coords, 2)
    }
    previous = None
    _, end = _angular_wall(F(1), half_edge2)
    for probe in (120, 135, 136, 140, 150, 154, 155, 170):
        query = DFNDQuery(probe_radius=probe / 1000, connectivity_policy='shared_faces')
        raw = net.get_topography(query=query, backend='python', workers=1, min_size=0)
        topo = _topography_from_dfnd_result(None, net, raw)
        view = topo.get_center_volume_balance()
        s = radius + F(topo.dfnd.dfn.query.probe_radius)
        wall, primitive = _angular_wall(s, half_edge2)
        fit = _volume(view['fit'])
        _balanced(fit - (end - primitive))
        if previous is not None:
            last_volume, last_primitive = previous
            _balanced(last_volume - fit - (primitive - last_primitive))
        previous = fit, primitive
        if probe >= 155:
            assert not view['components'] and wall.upper == fit.upper == 0
            continue
        (row,) = view['components'].values()
        opened = probe < 136
        assert len(row['opening_ids']) == (4 if opened else 0)
        assert fit == _volume(view['ocean' if opened else 'enclosed'])
        assert _volume(view['enclosed' if opened else 'ocean']).upper == 0
        surfaces = topo.get_feature_wall_areas(row['feature_id'])
        roles = topo.get_feature_atom_contacts(row['feature_id'])
        assert roles['wall'] == surfaces['wall']
        assert roles['contactable_atom_indices'] == [0, 1, 2, 3]
        lo, hi = area_bounds(surfaces['wall'])
        assert lo <= wall.lower <= wall.upper <= hi
        for part in roles['atoms'].values():
            lo, hi = area_bounds(part['wall'])
            assert 4 * lo <= wall.lower <= wall.upper <= 4 * hi
