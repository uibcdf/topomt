import pytest

from devtools.benchlab import adaptive_throat as study


def test_bracket_uses_overshoot_as_a_bound_without_mistaking_it_for_a_split():
    seen = []

    def observe(radius):
        seen.append(radius)
        if radius >= 0.30:
            return 'mouth_loss'
        return 'joined' if radius < 0.235 else 'separate'

    result = study.choose(0.2, observe)
    lo, hi = result['bounds']
    assert result['status'] == 'separate' and result['selected'] == hi
    assert lo < 0.235 <= hi and hi - lo <= study.WIDTH
    assert seen[:2] == [0.2, 0.4]
    assert len(seen) == len(set(seen))


@pytest.mark.parametrize('outcome', ['mouth_loss', 'extra_component'])
def test_competing_event_never_supplies_a_separating_probe(outcome):
    result = study.choose(0.2, lambda r: 'joined' if r < 0.23 else outcome)
    assert result['status'] == outcome and result['selected'] is None


def test_budget_and_ambiguity_return_without_prediction():
    seen = []

    def observe(r):
        seen.append(r)
        return 'joined'

    result = study.choose(0.2, observe)
    assert len(seen) == 5 and result['status'] == 'censored'
    assert result['selected'] is None
    assert (
        study.choose(0.2, lambda r: 'joined' if r == 0.2 else 'ambiguous')['selected']
        is None
    )
    for bad in [0, -1, float('inf'), float('nan')]:
        with pytest.raises(ValueError):
            study.choose(bad, observe)


def test_mouth_containment_and_ownership():
    ends = [{1, 2}, {5, 6}]
    assert study.state([([1, 3, 6], [[6], [1]])], ends) == 'joined'
    assert study.state([([1, 3], [[1]]), ([5], [[5]])], ends) == 'separate'
    assert study.state([([1, 2], [[1], [2]])], ends) == 'ambiguous'
    assert study.state([([1, 6], [[1, 6]])], ends) == 'ambiguous'
    assert study.state([], ends) == 'mouth_loss'
    assert (
        study.state([([1], [[1]]), ([2], []), ([5], [[5]])], ends) == 'extra_component'
    )


def test_four_ring_development_pair_keeps_ambiguity():
    from devtools.benchlab.moving_throat import model_for
    from devtools.benchlab.probe_access_volumes import native_data

    for name in ('early', 'late'):
        base = native_data(model_for(name), backend='python')
        result, cache = study.search(base)
        assert result['status'] == 'separate' and len(cache) == 20
        assert all(d.network is base.network for d in cache.values())
        assert result['sides']['tie'] == ([] if name == 'early' else [15])
        assert result['samples'][1]['status'] == 'mouth_loss'
        if name == 'late':
            assert result['incident_on_losses'] == [[11, 15, 1], [12, 15, 1]]
