"""Require individual mouths and direct incidence to a central piece."""

import gzip
import json
from copy import deepcopy

from devtools.benchlab.junction_reference import LAB, Y
from devtools.benchlab.terminal_incidence import assess_fan


def _report():
    parts = [dict(part_ids=[i], opening_ids=[i] if 0 < i < 4 else []) for i in range(5)]
    return dict(
        opening_ids=[1, 2, 3],
        candidates={
            'intact': dict(
                status='separating', pieces=parts, blocked_portals=[0, 1, 2, 3]
            ),
            'tied': dict(status='separating', pieces=parts, blocked_portals=[0, 1, 2]),
        },
        overlay=dict(
            portals={
                0: dict(part_ids=[0, 1]),
                1: dict(part_ids=[0, 2]),
                2: dict(part_ids=[0, 3]),
                3: dict(part_ids=[1, 4]),
            }
        ),
    )


def test_admission_depends_on_direct_attachment_and_unique_mouths():
    source = _report()
    source['candidates']['outside'] = deepcopy(source['candidates']['intact'])
    source['candidates']['outside']['pieces'][1]['opening_ids'].append(2)
    source['candidates']['indirect'] = deepcopy(source['candidates']['intact'])
    source['overlay']['portals'][4] = dict(part_ids=[1, 2])
    source['candidates']['indirect']['blocked_portals'] = [0, 2, 3, 4]
    got = assess_fan(source)
    assert got['candidates']['outside']['status'] == 'merged_or_split_openings'
    assert got['candidates']['indirect']['status'] == 'no_direct_center'
    assert got['status'] == 'single_extent'
    assert got['extents'] == [{'parts': [0], 'candidates': ['intact', 'tied']}]
    assert got['candidates']['intact']['unassigned_pieces'] == [[4]]


def test_multiple_centers_remain_visible_and_two_mouths_abstain():
    source = _report()
    for k, mouth in enumerate((1, 2, 3), 4):
        source['overlay']['portals'][k] = dict(part_ids=[4, mouth])
    source['candidates']['intact']['blocked_portals'].extend((4, 5, 6))
    got = assess_fan(source)
    assert got['candidates']['intact']['status'] == 'multiple_centers'
    assert got['status'] == 'multiple_extents'
    assert got['common_parts'] == [] and got['disputed_parts'] == [0, 4]
    assert assess_fan({'opening_ids': [1, 2]})['status'] == 'insufficient_openings'


def test_y_regression_preserves_the_witness_localization_failure():
    data = json.loads(
        gzip.decompress((LAB / Y / 'terminal_incidence_v1.json.gz').read_bytes())
    )
    rows = data['results']
    early = rows['235']['core_witness_check']
    assert early['admitted_extents'] == len(early['extents_with_graph_witness']) == 3
    assert all(
        observation['graph_witnesses_inside']
        and not observation['contains_reference_anchor']
        for result in early['candidates'].values()
        for observation in result
    )
    late = rows['240']['core_witness_check']
    (candidate,) = late['candidates'].values()
    (center,) = candidate
    assert center['graph_witnesses_inside'] and center['contains_reference_anchor']
