"""Check local escape and first wall contact on fixed synthetic corridors."""

import json
from fractions import Fraction as F

import pytest

from devtools.benchlab.wall_rays import first_event
from devtools.reference_validator.model import Atom, Box, Model, point
from topomt.dfnd import available_dfnd_backends


def test_first_contact_ties_tangency_boundary_and_range():
    origin, direction = point((0, 0, 0)), point((1, 0, 0))
    box = Box(point((-1, -1, -1)), point((1, 1, 1)))

    def cast(balls, limit=2):
        model = Model(
            tuple(Atom(i, point(c), F(r)) for i, c, r in balls), F(0), box, '0' * 64
        )
        return first_event(model, origin, direction, F(limit))

    tangent = (7, (F(1, 2), F(1, 8), 0), F(1, 8))
    tied = (3, (F(3, 4), 0, 0), F(1, 4))
    close = (9, (F(3, 4) + F(1, 2**90), 0, 0), F(1, 4))
    for order in ((tangent, tied, close), (close, tied, tangent)):
        hit = cast(order)
        assert hit['kind'] == 'wall' and hit['atoms'] == [3, 7]
        assert list(map(F, hit['distance_nm'])) == [F(1, 2)] * 2
    assert cast([tangent], F(1, 3))['kind'] == 'range'
    assert cast([tangent], F(1, 2))['kind'] == 'wall'
    assert cast([])['kind'] == 'hull'
    assert cast([(5, (F(5, 4), 0, 0), F(1, 4))])['kind'] == 'wall'
    assert cast([(5, (F(1, 4), 0, 0), F(1, 4))])['kind'] == 'excluded'
    with pytest.raises(ValueError, match='unit'):
        first_event(Model((), F(0), box, '0' * 64), origin, point((1, 1, 0)), F(1))


def test_continuous_groove_and_tube_controls():
    from devtools.benchlab import local_exit_reference as ref

    saved = json.loads((ref.ARTIFACTS / 'reference.json').read_bytes())
    assert ref.reference_study() == saved
    proof = saved['groove_prism']
    assert F(proof['upper_atom_margin_nm2']) > 0
    assert F(proof['newly_free_lower_volume_nm3']) == F(1, 100**3)
    for key in ('surface_groove', 'straight_tube_narrow_dense'):
        for row in saved['cases'][key]:
            if key == 'surface_groove':
                assert row['local_exits'] == [True] * 7
            else:
                assert row['local_exits'] == [False] * 7
                assert (
                    row['wall_cover']['facets'] > 0 and row['wall_cover']['leaves'] > 0
                )
                assert len(row['through_path_nm']) >= 3


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_local_exits_and_full_hull_opening_ownership(backend):
    from devtools.benchlab import local_exit_reference as ref
    from devtools.benchlab.local_exit_study import observe_profile
    from topomt import get_attribution

    reference = json.loads((ref.ARTIFACTS / 'reference.json').read_bytes())
    saved = json.loads((ref.ARTIFACTS / 'observations.json').read_bytes())
    assert reference['protocol_sha256'] == saved['protocol_sha256']
    for case, profiles in reference['cases'].items():
        for exact, recorded in zip(profiles, saved['cases'][case], strict=True):
            actual = observe_profile(case, exact['probe_A'], backend=backend)
            assert get_attribution(actual)['status'] == 'recorded'
            for key in (
                'model_sha256',
                'stations',
                'openings',
                'public_features',
                'through_opening_ids',
            ):
                assert actual[key] == recorded[key]
            assert actual['model_sha256'] == exact['model_sha256']
            assert len(actual['openings']) == {
                'surface_groove': 1,
                'straight_tube_narrow_dense': 2,
            }.get(case, 49)
            for station, expected in zip(
                actual['stations'], exact['local_exits'], strict=True
            ):
                assert (
                    station['local_exit']
                    == {True: 'proved', False: 'ruled_out', None: 'unresolved'}[
                        expected
                    ]
                )
                assert len(station['rays']) == 12
                if expected:
                    assert (
                        station['exit_opening_id']
                        in station['globally_reachable_openings']
                    )
            if case == 'straight_tube_narrow_dense':
                assert len(set(actual['through_opening_ids'])) == 2
            if case.startswith('pathological_'):
                assert len({p['reference_witness'] for p in actual['openings']}) == 49
                assert all(p['patch_ids'] for p in actual['openings'])
