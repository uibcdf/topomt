"""Guard the scope of automatic wall support and enclosed-volume certificates."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.wet_support_selection import interior_inset, paired_run_bounds
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free


def _fixture():
    box = Box(point((-2, -2, -2)), point((2, 2, 2)))
    return Model.from_spheres([point((0, 1, 2))], [F(1, 4)], F(1, 4), domain=box)


def test_inset_carries_a_strictly_free_edge_into_the_hull():
    model = _fixture()
    path = [point((-1, 0, 2)), point((1, 0, 2))]
    inner, fraction, margin = interior_inset(model, path)
    assert 0 < fraction <= F(1, 4)
    assert margin > 0
    assert all(p[2] < 2 for p in inner)
    assert segment_is_free(model, *inner)


def test_runs_join_only_where_coverage_reaches_the_shared_endpoint():
    a = [(F(3, 4), F(1))]
    b = [(F(0), F(1, 2)), (F(3, 4), F(1))]
    # The first two intervals join across the edge endpoint.
    assert paired_run_bounds([(F(2), a), (F(2), b)]) == (F(2), F(3, 2))
    assert paired_run_bounds([(F(2), a), (F(2), b[:1]), (F(1), [])]) == (
        F(3, 2),
        F(3, 2),
    )


def test_frozen_support_and_enclosure_remain_separate_from_catalogue_labels():
    path = STUDIES / 'wet_morphology_controls' / 'support_selection_v1.json.gz'
    with gzip.open(path, 'rt') as stream:
        record = json.load(stream)
    assert {row['charted_planes'] for row in record['corner']} == {1, 3}
    assert all(row['readback_preserved'] for row in record['corner'])
    (folded,) = [row for row in record['corner'] if row['charted_planes'] == 3]
    assert sum(len(e['directions']) == 2 for e in folded['reaches'][0]['edges']) == 2
    assert all(reach['total_paired_nm'] == ['0', '0'] for reach in folded['reaches'])
    by_case = {row['system']: row for row in record['planar']}

    def run(case):
        return list(
            map(F, by_case[case]['layers'][0]['reaches'][1]['longest_paired_nm'])
        )

    assert run('wide')[1] < run('narrow')[0]
    assert run('transition') == run('narrow')
    for row in record['planar']:
        assert row['parent'] == 'POC-1'
        for layer in row['layers']:
            for reach in layer.get('reaches', []):
                assert F(reach['longest_paired_nm'][0]) <= F(
                    reach['total_paired_nm'][0]
                )
                assert F(reach['total_paired_nm'][1]) <= F(reach['course_length_nm'][1])
    for well in record['wells'].values():
        assert F(well['certified_volume_nm3']) > 0
        assert well['outside_samples'][0]['access'] == 'open'
        assert well['outside_samples'][-1]['access'] == 'excluded'
        assert all(
            (row['access'], row['feature_type']) == ('enclosed', 'void')
            for row in well['interval_samples']
        )
