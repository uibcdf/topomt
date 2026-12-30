from fractions import Fraction as F

import pytest

from devtools.benchlab import bent_trench_sections as sections
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.partly_covered_groove import _box_margin
from devtools.benchlab.wall_extent import _union
from devtools.reference_validator.model import Box, point


def test_route_trace_splits_inside_a_segment_and_at_an_original_vertex():
    path = [point(p) for p in ((0, 0, 1), (2, 0, 1), (2, 2, 1))]
    rows = sections.trace(path, ((0, F(1)), (1, F(0)), (1, F(1))))
    assert rows is None
    rows = sections.trace(path, ((0, F(1)), (1, F(1))))
    assert rows is not None
    assert [row.signs for row in rows] == [(-1, -1), (1, -1), (1, -1), (1, 1)]
    assert rows[0].end == point((1, 0, 1))
    assert rows[-1].start == point((2, 1, 1))
    with_vertex = [point(p) for p in ((0, 0, 1), (1, 0, 1), (2, 0, 1))]
    vertex_rows = sections.trace(with_vertex, ((0, F(1)),))
    assert vertex_rows is not None
    assert vertex_rows[0].end == vertex_rows[1].start == with_vertex[1]


def test_simultaneous_crossing_requires_a_separate_path_certificate():
    path = [point(p) for p in ((0, 0, 1), (2, 2, 1))]
    assert sections.trace(path, ((0, F(1)), (1, F(1)))) is None


def test_refinement_station_requires_a_unique_intersection():
    one_crossing = [point(p) for p in ((0, 0, 1), (2, 0, 1), (2, 2, 1))]
    assert sections.station(one_crossing, 0, F(1)) == point((1, 0, 1))
    two_crossings = [point(p) for p in ((0, 0, 1), (2, 0, 1), (0, 2, 1))]
    with pytest.raises(ValueError, match='unique'):
        sections.station(two_crossings, 0, F(1))


def test_held_out_section_refinement_preserves_the_groove_but_changes_the_cleft():
    case = sections.coverage.CASE
    coarse = _read(
        case / 'sections_coarse_v1.json.gz',
        '601e2b6059ed5502c67bf63e7e8ca824e3879f572cb191d336f2044f23caa177',
    )
    refined = _read(
        case / 'sections_refined_v1.json.gz',
        '496d491387ec1234fae5da9a978576ccb3a4a02c663a67370ef285766539d356',
    )
    assert coarse['state'] == refined['state']
    assert len(coarse['planes']) == 4 and len(refined['planes']) == 6
    for data, crossing_counts in ((coarse, [1, 0]), (refined, [2, 1])):
        assert data['coverage_sha256'] == sections.COVERAGE
        assert (
            list(map(lambda c: len(c['portals']), data['chains'].values()))
            == crossing_counts
        )
        assert not data['measures']['pieces']['overlap']
        assert F(data['measures']['far_narrow_end_nm3'][0]) > 0
        assert F(data['measures']['cores']['groove']['fraction']) == F(13, 15)
        for k, chain in data['chains'].items():
            assert chain['status'] == 'measured'
            assert set(chain['parts']) == set(data['measures']['pieces'][f'{k}_only'])
            transitions = [
                [a['part'], b['part']]
                for a, b in zip(chain['intervals'], chain['intervals'][1:])
                if a['part'] != b['part']
            ]
            assert len(transitions) == len(chain['portals'])
            for pair, portal in zip(transitions, chain['portals'], strict=True):
                assert set(pair) == set(
                    data['crossed_portals'][str(portal)]['part_ids']
                )
    old, new = (r['measures'] for r in (coarse, refined))
    assert F(old['cores']['cleft']['fraction']) == 1
    assert F(new['cores']['cleft']['fraction']) == F(49, 54)
    assert F(new['shares']['cleft_only'][1]) < F(old['shares']['cleft_only'][0])
    assert max(F(r['shares']['groove_only'][0]) for r in (old, new)) <= min(
        F(r['shares']['groove_only'][1]) for r in (old, new)
    )


def test_lost_cleft_prism_can_still_reach_the_measured_course_transversely():
    course, coverage, paths, _ = sections._inputs()
    assert course['probe_nm'] == str(sections.trench.PROBE)
    core = coverage['reference']['cores']['cleft']
    lo = point(list(map(F, core['lower_nm'])))
    hi = point(list(map(F, core['upper_nm'])))
    cleft, groove = (tuple(map(F, pair)) for pair in coverage['bands_nm'])
    x0 = sum(cleft) / 2
    y0 = groove[0]
    lost = Box(point((x0, y0, lo[2])), hi)
    model = sections.trench.fixture()
    assert _box_margin(model, lost) > 0
    # Check the full free cross section from the missed slice to the
    # measured line at y=0. This enlarged box fits inside the original core.
    bridge = Box(point((x0, 0, lo[2])), hi)
    assert _box_margin(model, bridge) > 0
    assert bridge.lower[2] < sections.trench.HEIGHT < bridge.upper[2]
    assert _union(
        (max(x0, min(a[0], b[0])), min(hi[0], max(a[0], b[0])))
        for a, b in zip(paths['cleft'], paths['cleft'][1:])
        if a[1] == b[1] == 0 and a[2] == b[2] == sections.trench.HEIGHT
    ) == [(x0, hi[0])]
    assert (hi[0] - x0) * (hi[1] - y0) * (hi[2] - lo[2]) == F(core['volume_nm3']) * F(
        5, 54
    )
