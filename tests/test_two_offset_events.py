from devtools.benchlab.two_offset_events import WIDTH, _bisect


def test_bisection_resolves_distinct_events_and_retains_censored_endpoints():
    thresholds = {'chamber': 1.75, 'competing': 1.25, 'survives': 1.875, 'censored': 3}
    observed = []

    def sample(radius):
        observed.append(radius)
        return {name for name, limit in thresholds.items() if radius < limit}

    result = _bisect(
        dict(chamber=[1, 2], competing=[1, 2], survives=[1, 2], censored=[2, None]),
        sample,
    )
    assert result['chamber'][0] > result['competing'][1]
    assert result['survives'][0] > result['chamber'][1]
    assert result['censored'] == [2, None]
    assert len(set(observed)) == len(observed)
    assert all(
        0 < result[k][1] - result[k][0] <= WIDTH
        for k in ('chamber', 'competing', 'survives')
    )
