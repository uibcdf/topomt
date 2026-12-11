"""Check an unchanged graph search against physical mouth and throat closures."""

import gzip
import json
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256

import pytest

from devtools.benchlab import mouth_competition as study


@pytest.fixture(scope='module')
def replay():
    return study.run()


@pytest.mark.parametrize(
    'name,offset,upper,selected',
    [
        ('mouth_first', 2**-10, (1, 1), False),
        ('throat_first', -(2**-10), (2, 2), True),
        ('simultaneous', 0, (2, 1), False),
        ('narrow_interval', -(2**-25), (2, 1), False),
    ],
)
def test_frozen_search_and_independent_endpoints(replay, name, offset, upper, selected):
    model = study.fixture(name)
    parent = study.prior.model_for('early')
    assert model.probe == parent.probe
    assert model.atoms[4:] == parent.atoms[4:]
    for atom, original in zip(model.atoms[:4], parent.atoms[:4], strict=True):
        assert atom.center == original.center and atom.source_id == original.source_id
        assert atom.radius == Fraction(5, 16) + Fraction(offset)

    case = replay['cases'][name]
    assert case['scientific_attribution']['references']
    search, checks = case['search'], case['checks']
    assert len(search['samples']) == 20
    lo, hi = search['bounds']
    critical = max(a.radius for a in model.atoms)
    assert (
        (Fraction(lo) + critical) ** 2
        < Fraction(9, 32)
        <= (Fraction(hi) + critical) ** 2
    )
    assert 0 < hi - lo <= 2**-20
    for key, counts in [('lower', (1, 2)), ('upper', upper), ('after_both', (2, 1))]:
        proof = checks[key]['proof']
        assert (proof['regions'], proof['openings']) == counts
        loc = proof['locations']
        assert loc['left']['free'] == (counts[1] == 2)
        assert loc['right']['free'] and loc['throat']['free'] == (counts[0] == 1)
        assert loc['left_room']['free'] and loc['right_room']['free']
        assert (loc['left_room']['region'] == loc['right_room']['region']) == (
            counts[0] == 1
        )
        assert loc['right']['region'] == loc['right_room']['region']
    if selected:
        assert search['selected'] == hi and search['status'] == 'separate'
        assert search['crossings'] == [[4, 6, 1], [5, 8, 1]]
        assert search['incident_on_losses'] == []
        assert case['scores'] == dict(correct=list(range(18)), wrong=[], undecided=[])
    else:
        assert search['selected'] is None and search['status'] == 'mouth_loss'
        assert not {'sides', 'crossings', 'incident_on_losses'} & search.keys()
        assert 'scores' not in case


def test_same_sampled_closures_can_hide_different_physics(replay):
    narrow = replay['cases']['narrow_interval']
    tied = replay['cases']['simultaneous']
    assert narrow['search']['bounds'] == tied['search']['bounds']
    for a, b in zip(
        narrow['search']['samples'], tied['search']['samples'], strict=True
    ):
        assert all(a[k] == b[k] for k in ('probe_nm', 'status', 'groups'))
    check = narrow['checks']['inside']
    lo, hi = narrow['search']['bounds']
    assert lo < check['probe_nm'] < hi
    assert check['probe_nm'] not in {s['probe_nm'] for s in narrow['search']['samples']}
    assert (check['proof']['regions'], check['proof']['openings']) == (2, 2)
    assert not check['proof']['locations']['throat']['free']


def test_wrong_opening_owner_fails_even_with_correct_counts(replay):
    check = deepcopy(replay['cases']['throat_first']['checks']['upper'])
    a, b = check['native']['openings']
    a['component_id'], b['component_id'] = b['component_id'], a['component_id']
    with pytest.raises(ArithmeticError, match='owner'):
        study.check_incidence(check['native'], check['proof'])


def test_frozen_record(replay):
    raw = (study.prior.CASE / 'mouth_competition_results_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        'adc160ffcda9657c5933dd8af603bb917ea1dee8352fcccef2502bea3f709b8f'
    )
    saved = json.loads(gzip.decompress(raw))
    current = json.loads(json.dumps(replay))
    # The active distribution version can change between scientific replays.
    for record in (saved, current):
        for case in record['cases'].values():
            refs = case.pop('scientific_attribution')['references']
            assert any(r['context']['method'] == 'dfnd' for r in refs)
    assert current == saved
