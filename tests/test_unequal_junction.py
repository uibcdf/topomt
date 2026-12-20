"""Check the reserved unequal three-arm system and its corresponding bend."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import unequal_junction as study
from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.shape_study import locate
from devtools.benchlab.slab_exits import SlabExits
from topomt.dfnd import available_dfnd_backends


def _frozen(case):
    raw = (study.CASE / 'observations_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '9b925acea4bd0845e0dfba3df28472799b071e18272e9789d459f525db678c30'
    )
    saved = json.loads(gzip.decompress(raw))
    assert (
        saved['input_sha256'] == study.INPUT
        and saved['protocol_sha256'] == study.PROTOCOL
    )
    return saved['cases'][case]


@pytest.mark.parametrize(('case', 'degree'), zip(study.CASES, (3, 2), strict=True))
def test_reserved_geometry_has_the_expected_outlet_incidence(case, degree):
    model, design, vacancies = study.fixture(case)
    assert len(model.atoms) == 175 - len(vacancies)
    control = study.check_geometry(case, model, design, vacancies)
    assert len(control['cut_pieces']) == degree
    assert all(len(piece['mouths']) == 1 for piece in control['cut_pieces'])
    assert control['center_nm'] == ['1/4', '-1/4', '0']
    assert control['shortest_arm_nm'] == str(F(1, 2) if degree == 3 else F(3, 4))


def test_matched_bend_only_fills_the_shortest_arm():
    fork, _, _ = study.fixture(study.CASES[0])
    bend, _, _ = study.fixture(study.CASES[1])
    assert set(fork.atoms) < set(bend.atoms)
    extra = set(bend.atoms) - set(fork.atoms)
    assert {a.center for a in extra} == {
        (F(1, 4), F(-1, 4), z) for z in (F(1, 4), F(1, 2))
    }


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(('case', 'degree'), zip(study.CASES, (3, 2), strict=True))
def test_native_predictions_reproduce_the_reserved_pair(case, degree, backend):
    model, design, holes = study.fixture(case)
    saved = _frozen(case)
    independent = study.check_geometry(case, model, design, holes)
    assert all(saved['reference'][k] == v for k, v in independent.items())
    _, _, mouths, observed = study.native(model, backend)
    assert observed == saved['prediction']['baseline']
    assert len(mouths) == degree
    if degree == 2:
        assert observed['inference'] is None
        assert saved['score']['status'] == 'no_terminal_triple'
    else:
        result = observed['inference']
        assert [len(zone) for zone in result['initial']['zones']] == [4]
        assert all(
            [len(zone) for zone in r['zones']] == [3]
            for r in result['thinned'].values()
        )


def test_reconstruction_contains_the_reference_and_overestimates_its_extent():
    case = study.CASES[0]
    model, _, _ = study.fixture(case)
    saved = _frozen(case)
    data, graph, _, baseline = study.native(model, 'python')
    slab = SlabExits(model, lambda p: _opening(graph, locate(data, p)))
    spatial = saved['prediction']['spatial']
    scored = study.score(
        model, data, graph, baseline, spatial, slab, saved['reference']
    )
    assert json.loads(json.dumps(scored)) == saved['score']
    for key, candidate in scored['candidates'].items():
        assert candidate['arms'] == ['north', 'upper', 'west']
        assert candidate['point_pass'] and candidate['witnesses_pass']
        for grid, geometry in candidate['spatial'].items():
            assert geometry['contains_point']
            assert F(geometry['missed_A3'][1]) < F(1, 10**6)
            assert F(geometry['difference_A3'][0]) > F(candidate['difference_A3'][1])
            cut = spatial[key]['grids'][grid]
            assert cut['inside'] == [[]]
            assert all(parts == [[int(key)]] for key, parts in cut['caps'].items())
