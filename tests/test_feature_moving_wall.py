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
        for atom in view['atoms'].values():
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
