"""Check the slotted trench predictions independently of DFND."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import slotted_trench_reference as ref
from devtools.reference_validator.model import Box
from devtools.reference_validator.verify.geometry import segment_is_free


@pytest.mark.parametrize(
    'case,count', [('shallow', 93), ('deep', 165), ('boundary', 117), ('slot', 179)]
)
def test_full_walls_and_unchanged_atom_map(case, count):
    base = ref.fixture(case, ref.PROBES[0])
    assert len(base.atoms) == count
    assert list(a.source_id for a in base.atoms) == list(range(count))
    assert [a.center for a in base.atoms] == sorted({a.center for a in base.atoms})
    assert base.atoms == ref.fixture(case, ref.PROBES[-1]).atoms
    assert isinstance(base.domain, Box)
    assert base.domain.upper[:2] == (3 * ref.H, 2 * ref.H)


@pytest.mark.parametrize('probe', (F(3, 32), F(1, 8), F(5, 32)))
def test_routes_and_station(probe):
    for case in ref.LEVELS:
        model = ref.fixture(case, probe)
        points = ref.positions(model)
        assert len(points) == 8
        assert segment_is_free(model, points['station'], points['direct']) == (
            case != 'slot' or probe < F(1, 8)
        )
        for name, path in ref.routes(model).items():
            assert path[0] == points['station'] and path[-1] == points[name]
            if name != 'direct':
                assert segment_is_free(model, path[0], path[1])
                assert segment_is_free(model, path[1], path[2]) == (
                    probe < F(5, 32)
                    or (case != 'slot' and abs(path[-1][0]) < 15 * ref.H / 8)
                )


def test_tie_and_persistent_interior_have_different_supports():
    small = ref.PROBES[0]
    assert ref.strip('boundary', small)['center_tie_nm'] == '9/16'
    for p in ref.PROBES:
        shallow = ref.strip('shallow', p)
        deep = ref.strip('deep', p)
        assert F(shallow['width_nm'][0]) > F(shallow['depth_nm'][1])
        assert F(deep['depth_nm'][0]) > F(deep['width_nm'][1])
        assert ref.strip('slot', p) == deep
        assert F(deep['persistent_nm3']) == F(3, 32)
        assert 'persistent_nm3' not in shallow


def test_controls_reject_unregistered_geometry():
    with pytest.raises(ValueError):
        ref.fixture('longer', ref.PROBES[0])
    with pytest.raises(ValueError):
        ref.fixture('deep', F(1, 10))


@pytest.mark.parametrize('case', ref.LEVELS)
def test_bound_proofs_cover_every_station_and_exit(case):
    rows = ref.read(case)
    assert len(rows) == 3
    for p, row in zip(ref.PROBES, rows, strict=True):
        model = ref.fixture(case, p)
        full = row['full']
        assert full['model_sha256'] == model.digest
        assert full['regions'] == 1
        expected = {F(3, 32): 1, F(1, 8): 6, F(5, 32): 0}[p] if case == 'slot' else 1
        assert full['openings'] == expected
        ids = {
            v['opening'] for v in full['locations'].values() if v['opening'] is not None
        }
        assert len(ids) == expected
        assert all(len(v) == expected for v in full['incidence'].values())
        assert full['locations']['station']['free']
        lo, hi = map(F, full['volume_nm3'])
        assert 0 < lo <= hi and hi - lo <= F(1, 10**9)
        if case in ('slot', 'deep'):
            assert lo > F(3, 32)
        assert row['strip'] == ref.strip(case, p)
        assert len(row['routes']) == 7
        for k, path in row['routes'].items():
            assert path['clear'] == full['locations'][k]['free']


def test_escape_is_decided_by_the_last_lateral_exit():
    for row in ref.read('slot'):
        direct = row['routes']['direct']['capacity_nm']
        best = row['routes']['offset_1']['capacity_nm']
        assert list(map(F, direct)) == [F(1, 8), F(1, 8)]
        a, b = map(F, best)
        assert F(1, 8) < a <= b < F(5, 32)
        assert (8 * a / ref.H + 4) ** 2 <= 73 <= (8 * b / ref.H + 4) ** 2
