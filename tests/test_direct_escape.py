"""Check directional exposure without inferring walls from missing samples."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import direct_escape as study
from devtools.benchlab import lattice_exposure as lattice
from devtools.benchlab import square_window_reference as prism
from devtools.benchlab import u_departure_reference as departure
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.local_exit_reference import STUDIES, model_for, nm
from devtools.benchlab.wall_rays import along, hull_distance
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free


def test_contacts_and_missing_directions():
    box = Box(point([-4] * 3), point([4] * 3))
    model = Model.from_spheres([(1, 1, 0)], [1], 0, domain=box)
    p = point([0] * 3)
    row = study.check(model, [p])[0]
    assert set(row['rays']) == {'-00', '0-0', '00+', '00-'}
    assert set(row['octants']) == {'--+', '---'}
    # A blocked octant can have all three of its axial rays open.
    other = Model.from_spheres([(1, 1, 1)], [F(1, 2)], 0, domain=box)
    row = study.check(other, [p])[0]
    assert len(row['rays']) == 6
    assert len(row['octants']) == 7 and '+++' not in row['octants']
    for q in ([4, 0, 0], [1, 1, 0], [1, 0, 0]):
        with pytest.raises(ValueError):
            study.check(model, [point(q)])
    # An apparent floating point tangency must not overwrite an exact exit.
    with pytest.raises(ArithmeticError):
        study.check(model, [point([0, -F(1, 2**60), 0])])


def test_prism_axial_rays_hide_lateral_differences():
    for variant in prism.VARIANTS:
        model = prism.model(variant)
        profile = prism.profile(model)
        starts = study.prism_points()
        rows = study.check(model, starts)
        assert len(rows) == 15
        for start, row in zip(starts, rows, strict=True):
            z = start[2]
            open_side = (
                F(profile['entry_nm'][1]) < z < F(3, 2) - F(profile['exit_nm'][1])
            )
            assert not row['octants']
            assert {'00+', '00-'} <= set(row['rays'])
            assert len(row['rays']) == (6 if open_side else 2)


def test_known_entrances_contrast_with_the_broad_interior():
    missed = []
    for name, model, starts in study.controls():
        if name.startswith('pathological_'):
            rows = study.check(model, starts)
            assert len(rows) == 37
            for p, row in zip(starts, rows, strict=True):
                if min(p) == F('-0.725'):
                    axis = p.index(min(p))
                    rays = set(row['rays'])
                    assert study.RAYS[2 * axis] in rays
                    assert rays <= set(study.RAYS[2 * axis : 2 * axis + 2])
                    assert not row['octants']
                    if len(rays) == 1:
                        missed.append((name, p))
                if min(p) == F('-0.575'):
                    assert len(row['rays']) >= 3 and not row['octants']
                if min(p) >= F('-0.54'):
                    assert '+++' in row['octants']
        elif name.startswith('surface_groove'):
            assert all('00+' in row['rays'] for row in study.check(model, starts))
        elif name.startswith('straight_tube'):
            assert all(
                set(row['rays']) <= {'00+', '00-'} for row in study.check(model, starts)
            )
        elif name == 'window':
            predictions = departure.predict(model)
            for p, row in zip(starts, study.check(model, starts), strict=True):
                (key,) = [
                    k for k, (q, m) in departure.stations().items() if not m and q == p
                ]
                assert '00+' in row['rays']
                assert ('+00' in row['rays']) == (
                    F(predictions[key]['side']['distance_nm'][1]) == 0
                )
    assert missed == [
        (lattice.DISPLACED + '/0.4', tuple(map(nm, [-2.75, -7.25, -2.75])))
    ]


def test_missing_nominal_ray_has_a_nearby_free_exit_in_the_same_window():
    model = model_for(lattice.DISPLACED, 0.4)
    saved = _read(
        STUDIES / lattice.DISPLACED / 'lattice_jittered_04_v1.json.gz',
        'f9a2f1ed99e66265729d66c949ccd4711d75dee02f8354ed1fecc04c6294616b',
    )['source']
    assert saved['model'] == model.digest
    end = tuple(map(F, saved['openings']['negative_y_2_2']['witness_nm']))
    q = (end[0], nm(-7.25), end[2])
    p = (nm(-2.75), q[1], nm(-2.75))
    direction = (0, -1, 0)
    hit = along(p, direction, hull_distance(model, p, direction))
    assert not segment_is_free(model, p, hit)
    (atom,) = [a for a in model.atoms if a.source_id == 36]
    assert hit[1] < atom.center[1] < p[1]
    assert (
        sum((atom.center[i] - p[i]) ** 2 for i in (0, 2))
        < (atom.radius + model.probe) ** 2
    )
    assert sum((x - y) ** 2 for x, y in zip(p, q, strict=True)) < nm(0.12) ** 2
    assert segment_is_free(model, p, q) and segment_is_free(model, q, end)


def test_reproduce_all_signed_decisions():
    archive = _read(
        study.local.ROOT / 'devguide/evidence/dfnd_direct_escape_v1.json.gz',
        '01981105c1d3e86c571ae12e37b29d1b2d2710a16c83a6ed083ab1324f8bada9',
    )
    replay = study.survey()
    assert archive == replay
    assert len(replay['runs']) == 16
    assert sum(len(r['rows']) for r in replay['runs'].values()) == 243
