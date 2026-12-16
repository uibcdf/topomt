"""Check physical ownership across mesh-specific subdivisions."""

from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path

import pytest

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.lattice_exposure import _window
from devtools.benchlab.local_exit_reference import GROOVE, STUDIES, model_for, receipt
from devtools.benchlab.mesh_sections import (
    _OBSERVATIONS,
    _anchors,
    _check_areas,
    _check_hull_bands,
    _compare,
    _identity,
    _locate,
    _reconcile_grids,
    _verify_mesh,
)
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _interval, _profiles
from devtools.reference_validator.model import decode_point
from devtools.reference_validator.verify._interval import _exact
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from tests.test_lattice_exposure import OBSERVATIONS
from tests.test_limiting_contacts import _tip
from tests.test_swept_component import _split


def test_single_mesh_mode_rejects_an_unregistered_transect():
    with pytest.raises(ValueError, match='transect'):
        _compare('unregistered', 0.4, None)


def test_a_positive_wall_can_belong_to_an_atom_missing_from_the_wet_carrier():
    model, data = _tip(F(19, 8))
    _verify_mesh(model, data)
    rows = _profiles(model, data, 2)
    anchors = _anchors(model, rows, 2)
    found = _locate(data, anchors)
    tips = [key for key in anchors if key[-1] == 4]
    assert {key[0] for key in tips} == set(rows)
    for key in tips:
        a, b = anchors[key]
        assert point_is_free(model, a) and not point_is_free(model, b)
        assert 0 < _squared(a, b) <= F(1, 10**18)
        assert found[key] == [(0, 1, 2, 3)]


def test_a_shared_carrier_is_insufficient_to_merge_two_wet_parents():
    with pytest.raises(ValueError, match='one finite component'):
        _verify_mesh(*_split())


def test_compare_openings_by_witness_even_when_ids_and_patches_change():
    original: dict = dict(
        openings=[
            dict(id=i, reference_witness=i - 1, witness_nm=[str(i), '0', '0'])
            for i in (1, 2)
        ],
        through_opening_ids=[],
        stations=[
            dict(
                center_nm=['0', '0', '0'],
                component_id=1,
                region_ids=[2],
                candidate_hull_patch_ids=[3, 5],
                globally_reachable_openings=[1, 2],
                exit_opening_id=1,
                rays=[dict(kind='hull', exit_opening_id=2)],
            )
        ],
    )
    other = deepcopy(original)
    original['scientific_attribution'] = {'producer': 'archived build'}
    other['openings'][0].update(id=2, patch_ids=[10])
    other['openings'][1]['id'] = 1
    row = other['stations'][0]
    row.update(region_ids=[5, 6], candidate_hull_patch_ids=[10], exit_opening_id=2)
    row['rays'][0]['exit_opening_id'] = 1
    assert _identity(other) == _identity(original)
    assert 'scientific_attribution' in original
    row['rays'][0]['exit_opening_id'] = 2
    assert _identity(other) != _identity(original)
    other['openings'][1]['reference_witness'] = 0
    with pytest.raises(ValueError, match='witness'):
        _identity(other)


def test_cancelling_area_errors_in_two_openings_or_bands_are_detected():
    a, b = _exact(1), _exact(2)
    expected = {0: {'x': {0: a, 1: b}}, 1: {'x': {0: b, 1: a}}}
    _check_areas(expected, expected)
    with pytest.raises(ArithmeticError, match='opening'):
        _check_areas(expected, {0: expected[1], 1: expected[0]})
    with pytest.raises(ValueError, match='opening'):
        _check_areas(expected, {0: expected[0]})


def test_redistributing_wall_to_another_atom_on_the_shifted_grid_fails():
    model, data = _tip(F(19, 8))
    rows = _profiles(model, data, 2)
    _reconcile_grids(rows)
    walls = next(r['walls'] for r in rows[F(3, 20)].values() if 4 in r['walls'])
    walls[10] = walls.pop(4)
    with pytest.raises(ArithmeticError, match='atom'):
        _reconcile_grids(rows)


def _records():
    return _read(
        Path(__file__).resolve().parents[1]
        / 'devguide/evidence/dfnd_mesh_sections_v1.json.gz',
        'f2236ebfce2e37571cc37e1389a5fc4587578b006f309036783fb8c669fcea13',
    )['comparisons']


def _check_lattice(r, rows, patches, openings):
    suffix, digest = OBSERVATIONS[r['case'], r['probe_A']]
    prior = _read(
        STUDIES / 'pathological_jittered_cube' / f'lattice_{suffix}_v1.json.gz',
        digest,
    )
    assert prior['source']['model'] == r['model_sha256']
    (profile,) = (
        p
        for p in receipt(r['case'])['profiles']
        if p['probe_angstroms'] == r['probe_A']
    )
    for j, raw in enumerate(profile['opening_points_nm']):
        name = _window(decode_point(raw))
        expected = _interval(prior['openings'][name]['total'])
        for bands in openings[str(j)].values():
            assert agree(_sum(bands.values()), expected)
    assert set(prior['atoms']) == {str(site) for _, _, site in patches}
    for site, area in prior['atoms'].items():
        assert agree(
            _sum(row['walls'].get(int(site), _exact(0)) for row in rows[F()].values()),
            _interval(area),
        )
    assert agree(
        _sum(row['volume'] for row in rows[F()].values()),
        _interval(prior['moments'][0]),
    )


def test_record_reconciles_atom_membership_and_areas_with_both_meshes():
    records = _records()
    assert {(r['case'], r['probe_A']) for r in records} == {
        (GROOVE, 1.4),
        (GROOVE, 2.2),
        ('pathological_perfect_cube', 0.4),
        ('pathological_jittered_cube', 0.4),
    }
    for r in records:
        model = model_for(r['case'], r['probe_A'])
        assert model.digest == r['model_sha256']
        assert r['observations_sha256'] == _OBSERVATIONS
        rows = {
            F(s): {
                int(i): {
                    **{
                        k: _interval(a[k])
                        for k in ('wall', 'contact', 'hull', 'volume')
                    },
                    'walls': {int(j): _interval(v) for j, v in a['walls'].items()},
                }
                for i, a in bands.items()
            }
            for s, bands in r['sections'].items()
        }
        _reconcile_grids(rows)
        patches = {
            (s, i, j)
            for s, bands in rows.items()
            for i, a in bands.items()
            for j, v in a['walls'].items()
            if v.lower > 0
        }
        assert [(F(s), i, j) for s, i, j, *_ in r['anchors']] == sorted(patches)
        assert set(r['meshes']) == (
            {'baseline', 'alternative'} if r['case'] == GROOVE else {'baseline'}
        )
        openings = []
        for mesh in r['meshes'].values():
            openings.append(
                {
                    witness: {
                        g: {int(i): _interval(v) for i, v in bands.items()}
                        for g, bands in grids.items()
                    }
                    for witness, grids in mesh['openings'].items()
                }
            )
            wet = {tuple(mesh['cells'][j]) for j in mesh['wet']}
            assert len(wet) == len(mesh['wet'])
            assert len(mesh['carriers']) == len(patches)
            assert all(
                c and all(tuple(ids) in wet for ids in c) for c in mesh['carriers']
            )
            assert len(openings[-1]) == (1 if r['case'] == GROOVE else 49)
            _check_hull_bands(openings[-1], rows)
        if r['case'] != GROOVE:
            _check_lattice(r, rows, patches, openings[0])
        if len(openings) == 2:
            _check_areas(*openings)


def test_wet_vertices_omit_positive_wall_area_in_the_groove():
    expected = {
        1.4: [(19, 0, '16.17'), (21, 0, '18.18')],
        2.2: [(22, 10, '23.83'), (22, 10, '22.74')],
    }
    for r in _records():
        if r['case'] != GROOVE:
            continue
        for grid in r['sections'].values():
            patches = [
                (int(i), _interval(v))
                for row in grid.values()
                for i, v in row['walls'].items()
            ]
            atoms = {i for i, _ in patches}
            area = _sum(a for _, a in patches)
            for key, (omitted, extra, percent) in zip(
                ('baseline', 'alternative'), expected[r['probe_A']], strict=True
            ):
                mesh = r['meshes'][key]
                vertices = {v for i in mesh['wet'] for v in mesh['cells'][i]}
                assert len(atoms - vertices) == omitted
                assert len(vertices - atoms) == extra
                missed = _sum(a for i, a in patches if i not in vertices)
                percentage = _exact(100) * missed / area
                assert (
                    F(percent) - F(1, 200)
                    < percentage.lower
                    <= percentage.upper
                    < F(percent) + F(1, 200)
                )


def test_registered_contact_brackets_match_the_reported_local_support_counts():
    for r in _records():
        left = r['meshes']['baseline']['carriers']

        def misses(carriers):
            return sum(
                all(row[2] not in support for support in cells)
                for row, cells in zip(r['anchors'], carriers, strict=True)
            )

        if r['case'] == GROOVE:
            right = r['meshes']['alternative']['carriers']
            changed = sum(a != b for a, b in zip(left, right, strict=True))
            assert (len(left), changed, misses(left), misses(right)) == {
                1.4: (200, 179, 98, 89),
                2.2: (138, 133, 108, 110),
            }[r['probe_A']]
        else:
            assert (len(left), misses(left)) == {
                'pathological_perfect_cube': (234, 48),
                'pathological_jittered_cube': (243, 68),
            }[r['case']]
