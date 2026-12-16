"""A short transverse step can reach a side arm invisible from the center."""

import gzip
import json
from fractions import Fraction as F
from itertools import product
from time import perf_counter

import pytest

from devtools.benchlab import route_escape as rays
from devtools.benchlab import route_escape_study as study
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free


@pytest.mark.parametrize('name', sorted(study.DIGESTS))
def test_two_sections_distinguish_a_necessary_turn_from_a_closed_exit(name):
    model, tips, trials = study.inputs(name)
    grid = F(1, 4)
    radius = F(7, 32)
    assert {a.radius + model.probe for a in model.atoms} == {radius}
    sites = {a.center for a in model.atoms}
    checked = 0
    for t in trials:
        offset = t.get('offset', 0)
        if abs(offset) not in (32, 40) or t['p'][2]:
            continue
        p = t['p']
        delta = F(abs(offset), 1000)
        center = p[0] - F(offset, 1000)
        for label in ('north', 'south'):
            if tips[label][0] != center:
                continue
            sign = 1 if label == 'north' else -1
            assert tips[label] == (center, sign * 2 * grid, 0)
            # At the mouth the two vertical neighbors exclude |z| >= 0.36 Å.
            assert {
                (center, sign * j * grid, k * grid) for j, k in product((1, 2), (-1, 1))
            } <= sites
            assert delta**2 + (grid - F('0.036')) ** 2 < radius**2
            # At half distance a side neighbor excludes the full range of
            # heights a straight line can attain, or the entire section.
            assert (center + (grid if offset > 0 else -grid), sign * grid, 0) in sites
            cap = F('0.018') if abs(offset) == 32 else F('0.036')
            assert (grid - delta) ** 2 + cap**2 < radius**2
            for up in (-1, 1):
                path = rays.one_turn(rays.Station(model, p), (0, 0, up), (0, sign, 0))
                if abs(offset) == 40:
                    assert path is None
                    continue
                assert path is not None
                q, end = path
                assert segment_is_free(model, p, q) and segment_is_free(model, q, end)
                assert q[0] == p[0] == end[0] and q[2] == end[2]
                assert cap < up * q[2] < F('0.036')
                # Link the actual exit to its independently named opening on the hull.
                assert end[1] == tips[label][1] and segment_is_free(
                    model, end, tips[label]
                )
            checked += 1
    assert checked == 8


def test_turn_needs_orthogonal_directions_and_free_first_leg():
    model, _, _ = study.inputs('four_arm_crossing')
    at = rays.Station(model, (0, 0, 0))
    with pytest.raises(ValueError):
        rays.one_turn(at, (1, 0, 0), (1, 1, 0))
    with pytest.raises(ValueError):
        rays.one_turn(at, (0, 0, 1), (0, 0, 0))
    # The forward ray at y=0.8 clears both spheres. Reaching that
    # starting point would cross a grazing obstacle behind the ray.
    box = Box(point([-3] * 3), point([3] * 3))
    model = Model.from_spheres([(1.6, 0, 0.8), (-0.99, 0.3, 0)], [0, 0], 1, domain=box)
    assert rays.Station(model, (0, 0.8, 0)).shoot((1, 0, 0))
    assert rays.one_turn(rays.Station(model, (0, 0, 0)), (0, 1, 0), (1, 0, 0)) is None


@pytest.mark.parametrize(
    'name,empty,recovered',
    [
        (study.BEND, 34, 0),
        (study.Y, 7, 0),
        ('four_arm_crossing', 6, 4),
        ('paired_channel_junctions', 12, 4),
    ],
)
def test_one_turn_follow_up(name, empty, recovered):
    model, tips, trials = study.inputs(name)
    saved = study.ROOT / f'devguide/evidence/dfnd_route_escape_v1/{name}.json.gz'
    data = json.loads(gzip.decompress(saved.read_bytes()))
    assert model.digest == data['model_sha256']
    rows = data['rows']
    stations = [
        (i, t)
        for i, (t, row) in enumerate(zip(trials, rows, strict=True))
        if not row['frame']
    ]
    assert len(stations) == empty
    start = perf_counter()
    hits = []
    calls = 0
    for i, t in stations:
        at = rays.Station(model, t['p'])
        dirs = rays.frame(t['n'])
        for e, d in product(dirs, repeat=2):
            if sum(a * b for a, b in zip(e, d, strict=True)):
                continue
            calls += 1
            path = rays.one_turn(at, e, d)
            if path:
                hits.append((i, *path))
    print(name, calls, perf_counter() - start)
    assert calls == 8 * empty and len(hits) == 2 * recovered
    found = set()
    for i, q, end in hits:
        assert segment_is_free(model, q, end)
        (label,) = [
            k
            for k in ('north', 'south')
            if end[1] == tips[k][1] and segment_is_free(model, end, tips[k])
        ]
        assert data['openings'][label] in rows[i]['reachable']
        assert data['openings'][label] not in rows[i]['terminals']
        found.add((i, label))
    assert len(found) == recovered


def test_figure_shows_the_same_forward_ray_on_both_sections():
    from devtools.benchlab.plot_route_escape import draw

    fig = draw()
    assert len(fig.axes) == 2
    assert any(line.get_label() == 'One turn' for line in fig.axes[0].lines)
    assert all(line.get_label() != 'One turn' for line in fig.axes[1].lines)
