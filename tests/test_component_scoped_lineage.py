import gzip
import json
from fractions import Fraction
from hashlib import sha256
from types import SimpleNamespace

from devtools.benchlab.chamber_lineage import _schedule
from devtools.benchlab.neck_control_predictions import _opening_candidates


def test_unique_four_mouth_selection_leaves_other_components_intact():
    components = [
        dict(id=1, opening_ids=[]),
        dict(id=2, opening_ids=[1, 2, 3, 4]),
        dict(id=3, opening_ids=[5, 6]),
    ]
    assert _opening_candidates(components, component_scoped=True) == [components[1]]
    assert _opening_candidates(components, component_scoped=False) == []
    two = [*components, dict(id=4, opening_ids=[7, 8, 9, 10])]
    assert len(_opening_candidates(two, component_scoped=True)) == 2


def test_scoped_lineage_excludes_unrelated_footprints_and_openings():
    def cut(radius, components):
        rows = [
            dict(id=i, region_ids=nodes, opening_ids=mouths)
            for i, nodes, mouths in components
        ]
        return SimpleNamespace(
            dfn=SimpleNamespace(
                query=SimpleNamespace(probe_radius=radius),
                region_graph=dict(
                    nodes=[
                        dict(id=n, component_id=c['id'])
                        for c in rows
                        for n in c['region_ids']
                    ],
                    components=rows,
                    openings=[m for c in rows for m in c['opening_ids']],
                ),
            )
        )

    base = cut(0.1, [(8, [0, 1, 2, 3], [0, 1, 2, 3]), (9, [4], [4])])
    sealed = cut(0.2, [(10, [0], []), (11, [1], []), (12, [2], [4])])
    split = cut(0.3, [(20, [0], []), (21, [1], []), (22, [2], [])])
    maps = {
        (0.1, 0.2): dict(pairs=[[0, 0], [1, 2], [2, 4]]),
        (0.2, 0.3): dict(pairs=[[0, 0], [1, 0], [2, 2]]),
    }
    result = _schedule(
        [base, sealed, split], maps, {0: {1}, 1: {0, 2}, 2: {1, 3}, 3: {2}}, {3}, {0}
    )
    assert result['status'] == 'selected'
    assert result['selection']['footprints'] == {10: [0], 11: [2]}
    assert result['selection']['competing'] == [2, 3]
    assert [r['chosen_ids'] for r in result['rows']] == [[10], [20, 21]]


def test_offset_lineage_finds_the_sealed_chamber_and_preserves_open_error():
    from devtools.benchlab.component_scoped_evaluation import PREDICTIONS, REFERENCE
    from devtools.benchlab.four_window_chamber_reference import CASE

    raw = (CASE / 'component_lineage_predictions_v1.json.gz').read_bytes()
    scores = json.loads((CASE / 'component_lineage_scores_v1.json').read_bytes())
    assert sha256(raw).hexdigest() == scores['predictions_sha256'] == PREDICTIONS
    assert (
        sha256((CASE / 'offset_window_reference_v1.json.gz').read_bytes()).hexdigest()
        == (scores['reference_sha256'])
        == REFERENCE
    )
    prediction = json.loads(gzip.decompress(raw))
    assert len(prediction['controls']) == 5
    offset = prediction['offset']
    assert len(offset['other_open_cut_component_ids']) == 2
    assert offset['status'] == scores['status'] == 'selected'
    assert all(c['identity_agrees'] for c in scores['checks'][1:])
    assert all(c['incidence_agrees'] for c in scores['checks'])
    assert not offset['supports']['equal_votes']
    assert all(
        t['relative_vote']['arm'] < t['relative_vote']['central']
        for t in scores['ties'].values()
    )
    assert sorted(t['location'] for t in scores['ties'].values()) == [
        'arm',
        'arm',
        'central',
    ]
    (wrong,) = [t for t in scores['ties'].values() if t['location'] == 'central']
    assert Fraction(wrong['score']['captured'][0]) > 0
    assert wrong['score']['excess'] == ['0', '0']
    relative = scores['scores']['relative']
    assert Fraction(relative['excess'][0]) > 0
    assert Fraction(relative['missed'][0]) > Fraction(wrong['score']['captured'][1])
