import gzip
import json
from fractions import Fraction
from hashlib import sha256

from devtools.benchlab import chamber_lineage as study


def test_sealed_witness_checks_require_an_independently_closed_boundary():
    import pytest

    from devtools.benchlab.chamber_lineage_evaluation import inside_components
    from devtools.benchlab.four_window_chamber_reference import registration

    box, _, _ = registration()
    with pytest.raises(ValueError, match='boundary'):
        inside_components(
            study.model_for('upper_cap', 0.125), {}, box, central_openings=1
        )


def test_one_cap_is_an_atomwise_nested_transfer_and_predictions_replay():
    compact, upper, wide = [study.model_for(s, 0.125) for s in study.STATES]
    for a, b, c in zip(compact.atoms, upper.atoms, wide.atoms, strict=True):
        assert (
            a.source_id == b.source_id == c.source_id
            and a.center == b.center == c.center
        )
        assert a.radius >= b.radius >= c.radius
    assert sum(a != b for a, b in zip(compact.atoms, upper.atoms, strict=True)) == 1
    assert sum(b != c for b, c in zip(upper.atoms, wide.atoms, strict=True)) == 1
    stored = json.loads(
        gzip.decompress((study.CASE / 'lineage_predictions_v1.json.gz').read_bytes())
    )
    actual = json.loads(json.dumps(study.predict('upper_cap', backend='python')))
    for field in ('status', 'cuts', 'inclusions', 'schedules', 'open_model_sha256'):
        assert actual[field] == stored['states']['upper_cap'][field]


def test_all_sealed_descendants_and_open_extent_have_separate_score_receipts():
    raw_prediction = (study.CASE / 'lineage_predictions_v1.json.gz').read_bytes()
    raw_reference = (study.CASE / 'lineage_reference_v1.json').read_bytes()
    scores = json.loads((study.CASE / 'lineage_scores_v1.json').read_bytes())
    predictions = json.loads(gzip.decompress(raw_prediction))['states']
    assert sha256(raw_prediction).hexdigest() == scores['predictions_sha256']
    assert sha256(raw_reference).hexdigest() == scores['supplemental_reference_sha256']
    assert (
        sha256((study.CASE / 'reference_v1.json').read_bytes()).hexdigest()
        == scores['parent_reference_sha256']
    )
    assert [len(json.loads(raw_reference)['profiles'][s]) for s in study.STATES] == [
        2,
        10,
        2,
    ]
    volume_profiles = []
    for state in study.STATES:
        rows = scores['states'][state]['checks']
        assert len(rows) == 10 and all(r['hull_agrees'] for r in rows)
        volume_profiles.append(
            [tuple(map(Fraction, r['central_volume_nm3'])) for r in rows]
        )
        for row in rows[1:]:
            assert row['central_volume_agrees'] and row['component_volumes_agree']
            assert len(row['inside_ids']) == row['central_count']
            for selection in row['schedules'].values():
                assert selection['chosen_ids'] == row['inside_ids']
                assert selection['excess_nm3'] == selection['missed_nm3'] == ['0', '0']
        registered = predictions[state]['schedules']
        for name in ('full', 'coarse'):
            selection = registered[name]['selection']
            assert len(selection['footprints']) == 7 and len(selection['matches']) == 1
            open_scores = scores['states'][state]['open_scores'][name]
            assert set(open_scores) == set(selection['supports'])
            assert all(s['status'] == 'measured' for s in open_scores.values())
            assert all(
                open_scores[k]['excess'] == ['0', '0']
                for k in ('junction', 'footprint', 'nearer')
            )
            assert Fraction(open_scores['junction']['coverage'][1]) < Fraction(
                open_scores['footprint']['coverage'][0]
            )
            assert Fraction(open_scores['footprint']['coverage'][1]) < Fraction(
                open_scores['nearer']['coverage'][0]
            )
            assert Fraction(open_scores['nearer']['missed'][0]) > 0
            assert open_scores['nearer_or_tied']['missed'] == ['0', '0']
            assert Fraction(open_scores['nearer_or_tied']['excess'][0]) > 0
        assert (
            registered['full']['selection']['supports']
            == registered['coarse']['selection']['supports']
        )
        assert (
            scores['states'][state]['open_scores']['full']
            == scores['states'][state]['open_scores']['coarse']
        )
    for compact, upper, wide in zip(*volume_profiles, strict=True):
        assert compact[0] <= upper[1] and upper[0] <= wide[1]


def test_direct_transition_to_dry_has_no_remnant_to_select():
    from types import SimpleNamespace

    def cut(radius, nodes):
        graph = dict(nodes=nodes, components=[], openings=[])
        return SimpleNamespace(
            dfn=SimpleNamespace(
                query=SimpleNamespace(probe_radius=radius), region_graph=graph
            )
        )

    row = study._schedule(
        [cut(0.1, [dict(id=3)]), cut(0.2, [])],
        {(0.1, 0.2): dict(pairs=[])},
        {3: set()},
        {3},
        {3},
    )
    assert row == dict(status='no_sealed_remnant', selection=None, rows=[])


def test_competing_sources_preserve_ties_and_withhold_ambiguous_identity():
    adjacency = {0: {1}, 1: {0, 2}, 2: {1, 3}, 3: {2, 4}, 4: {3}}
    footprints = {10: {0, 1}, 20: {1, 4}}
    row = study.open_supports(adjacency, {4}, {0}, footprints)
    assert row['chosen'] == 10
    assert row['supports']['footprint'] == [0, 1]
    assert row['supports']['nearer'] == [0]
    assert row['ties'] == [1, 2]
    assert row['supports']['nearer_or_tied'] == [0, 1, 2]
    for zone, matches in [({1}, [10, 20]), ({2}, [])]:
        withheld = study.open_supports(adjacency, {4}, zone, footprints)
        assert withheld['matches'] == matches and withheld['chosen'] is None
        assert list(withheld['supports']) == ['junction']


def test_map_keeps_separate_regions_of_the_same_source_tetrahedron():
    import topomt as tpm
    from topomt import pyunitwizard as puw

    pdb = tpm.systems['separated_gates']['separated_gates.pdb']
    small = tpm.get_topography(
        str(pdb),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.38, 'angstroms'),
        backend='python',
        min_size=0,
    ).dfnd
    large = small.at_probe(puw.quantity(1.4, 'angstroms'), backend='python')
    pairs = dict(study.parent_pairs(small, large, backend='python'))
    joined = small.at_probe(puw.quantity(1.0, 'angstroms'), backend='python')
    joined_pairs = dict(study.parent_pairs(joined, large, backend='python'))
    cells = [c for c in large.dfn.region_graph['cells'] if len(c['region_ids']) > 1]
    assert cells
    for cell in cells:
        parents = {pairs[i] for i in cell['region_ids']}
        assert len(parents) == len(cell['region_ids'])
        assert {
            small.dfn.region_graph['nodes'][p]['tetrahedron_id'] for p in parents
        } == {cell['tetrahedron_id']}
        assert len({joined_pairs[i] for i in cell['region_ids']}) == 1
