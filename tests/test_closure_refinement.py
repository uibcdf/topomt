"""A bounded second pass on graph observations with competing events."""

from math import nextafter

import pytest

from devtools.benchlab.closure_refinement import refine

ENDS = [{0}, {3}]
JOINED = [([0, 1, 2, 3], [[0], [3]])]
LOST = [([0, 1], []), ([2, 3], [[3]])]
MOUTH = [([0, 1, 2, 3], [[3]])]
SPLIT = [([0, 1], [[0]]), ([2, 3], [[3]])]


@pytest.mark.parametrize(
    'stop,status', [(MOUTH, 'mouth_first'), (SPLIT, 'throat_first')]
)
def test_only_midpoints_and_first_informative_sample(stop, status):
    probes = []

    def observe(r):
        probes.append(r)
        return {1.5: JOINED, 1.75: LOST, 1.625: stop}[r]

    result = refine(ENDS, (1.0, 2.0), JOINED, LOST, observe)
    assert probes == [1.5, 1.75, 1.625]
    assert result['bounds'] == [1.5, 1.625]
    assert result['status'] == status
    assert result['selected'] == (1.625 if stop == SPLIT else None)


def test_exhaustion_does_not_prove_coincidence():
    result = refine(ENDS, (1.0, 2.0), JOINED, LOST, lambda r: LOST)
    assert len(result['samples']) == 8 and result['status'] == 'exhausted'
    assert result['bounds'] == [1.0, 1 + 2**-8]
    assert result['selected'] is None


@pytest.mark.parametrize('upper', [SPLIT, MOUTH])
def test_preserve_unambiguous_first_pass(upper):
    result = refine(ENDS, (1.0, 2.0), JOINED, upper, lambda _: pytest.fail())
    assert result['status'] == 'preserved' and result['samples'] == []
    assert result['selected'] is None


@pytest.mark.parametrize(
    'trial',
    [
        [([0, 1], [[0]]), ([2, 3], [])],
        [([0, 1], [[0]]), ([2, 3], [[2]])],
        [([0, 1], [[0]]), ([1, 3], [[3]])],
        [([0, 1], [[0]]), ([2], []), ([3], [[3]])],
        [],
    ],
)
def test_ambiguous_identity_or_unsupported_incidence_stops(trial):
    result = refine(ENDS, (1.0, 2.0), JOINED, LOST, lambda r: trial)
    assert result['status'] == 'unresolved'
    assert result['selected'] is None and result['bounds'] == [1.0, 2.0]


def test_no_duplicate_query_at_float_limit():
    result = refine(
        ENDS, (1.0, nextafter(1.0, 2.0)), JOINED, LOST, lambda _: pytest.fail()
    )
    assert result['status'] == 'precision_limit' and result['selected'] is None
