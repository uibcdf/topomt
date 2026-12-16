"""Check signed intersection bounds and the predeclared end-pair selection."""

from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import bend_section_study as main
from devtools.benchlab import bend_terminal_study as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.reference_validator.model import point


def test_project_only_the_free_part_of_a_carrier_in_both_directions():
    tri = tuple(point(p) for p in [(0, 0, 0), (0, 1, 0), (1, 0, 0)])
    # The tip is covered by a radius 1/2 disk. The highest free x
    # approaches 1 - 1/sqrt(8) along the sloping edge.
    pieces = [(tri, tri[2], F(1, 4))]
    for sign in (1, -1):
        row = study.margin(pieces, tri[0], point([0.5, 0, 0]), (7 * sign, 0, 0))
        lo, hi = map(F, row['margin_nm'])
        assert row['state'] == 'hit'
        assert 0 < lo <= hi < F(1, 2)
        assert (F(1, 2) - hi) ** 2 <= F(1, 8) <= (F(1, 2) - lo) ** 2
        assert hi - lo < F('1e-25')
    assert (
        study.margin(pieces, tri[0], point([0.8, 0, 0]), (1, 0, 0))['state'] == 'miss'
    )
    with pytest.raises(ValueError):
        study.margin(pieces, tri[0], tri[0], (1, 0, 0))


def test_selection_uses_the_smaller_margin_and_rejects_an_uncertain_sign():
    def pair(k, a, b):
        return dict(k=k, trials=[study.classify(F(lo), F(hi)) for lo, hi in (a, b)])

    rows = [
        pair(1, (-20, -10), (1, 2)),
        pair(2, (-4, -3), (3, 4)),
        pair(3, (-8, -3), (5, 6)),
        pair(4, (-4, 0), (10, 20)),
    ]
    assert study.select(rows)['k'] == 2
    assert study.select(rows[::-1])['k'] == 2
    assert study.select(rows[-1:]) is None


def test_saved_terminal_intersections_and_selected_planar_access():
    evidence = main.PLAN.parents[1] / 'evidence'
    source = _read(evidence / 'dfnd_bend_sections_v1.json.gz', study.MAIN)
    saved = _read(
        evidence / 'dfnd_bend_terminals_v1.json.gz',
        'b6d86347ed79428787778704de550d5ba520c768be2412c66c7d7d625fbe150b',
    )
    plan = main.PLAN.with_name('bend_terminal_protocol.md')
    assert saved['schema'] == 'topomt.benchlab.bend-terminals/1'
    assert (
        saved['protocol_sha256']
        == study.PROTOCOL
        == sha256(plan.read_bytes()).hexdigest()
    )
    assert saved['main_sha256'] == study.MAIN
    for key in ('model_sha256', 'result_key'):
        assert saved[key] == source[key]
    for name, oid, last in (('start', 2, (3, 3)), ('end', 3, (15, 4))):
        end = saved['ends'][name]
        assert end['opening'] == oid
        rows = end['rows']
        assert [r['k'] for r in rows] == list(range(1, 33))
        for r in rows:
            assert [t['half_span'] for t in r['trials']] == ['1/16', '1/8']
            for trial, limit in zip(r['trials'], last, strict=True):
                bounds = study.classify(*map(F, trial['margin_nm']))
                expected = 'hit' if r['k'] <= limit else 'miss'
                assert trial['state'] == bounds['state'] == expected
        best = study.select(rows)
        if name == 'start':
            assert best is end['selected'] is None and end['cuts'] == []
            continue
        assert best is not None and best['k'] == end['selected'] == 11
        for cut, trial, outlets in zip(
            end['cuts'], best['trials'], ([3], []), strict=True
        ):
            assert cut['position_nm'] == best['position_nm']
            assert cut['normal'] == trial['normal']
            assert (
                cut['present'] == cut['channel_openings'] == cut['reachable'] == outlets
            )
            assert len(cut['hits']) == 1 and not cut['hits'][0]['coplanar_next']
