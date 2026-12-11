from fractions import Fraction as F

import pytest

from devtools.benchlab import moving_throat as study


def test_only_radii_change_and_only_the_large_ring_closes():
    early, late = (study.model_for(k) for k in ('early', 'late'))
    assert [a.center for a in early.atoms] == [a.center for a in late.atoms]
    assert len(early.atoms) == 16
    for model, plane in [(early, F(-1, 4)), (late, F(1, 4))]:
        assert {a.center[0] for a in model.atoms if a.radius == F(5, 16)} == {plane}
        assert model.probe == F(0.215)
        assert set(model.domain.vertices) <= {a.center for a in model.atoms}
        for atom in model.atoms:
            assert (atom.radius + model.probe) ** 2 < 2 * F(3, 8) ** 2
            assert ((atom.radius + F(0.22)) ** 2 > 2 * F(3, 8) ** 2) == (
                atom.center[0] == plane
            )
            assert (atom.radius + model.probe) ** 2 > F(1, 4) ** 2 + F(3, 8) ** 2


def test_transfer_preserves_missing_carriers_and_unmatched_ends():
    assert study.transfer({0, 1, 2, 3}, [{0}, {3}], [({0, 1}, {0}), ({3}, {3})]) == {
        'a': [0, 1],
        'b': [3],
        'tie': [2],
    }
    assert study.transfer({0, 1, 2, 3}, [{0}, {3}], [({0, 1}, {0}), ({2, 3}, {2})])[
        'tie'
    ] == [2, 3]
    with pytest.raises(ValueError, match='carrier'):
        study.transfer({0, 1}, [{0}, {1}], [({0, 1}, {0}), ({1}, {1})])


def test_one_graph_two_planes_and_a_physically_lost_node():
    import gzip
    import json

    result = study.run()
    assert result['same_graph'] and result['changed'] == list(range(6, 12))
    for name, count in [('early', 18), ('late', 17)]:
        row = result[name]
        assert not row['straddling']
        assert [len(r['locations']) for r in row['references']] == [18, count]
        assert [r['regions'] for r in row['references']] == [1, 2]
        assert row['scores']['current']['wrong'] and row['scores']['flood']['wrong']
        assert len(row['scores']['cut']['undecided']) == 14
        recovered = row['scores']['two_probes']
        assert len(recovered['correct']) == count and not recovered['wrong']
        assert sorted(row['loss_checks']) == recovered['undecided']
    assert result['early']['lost'] == [[4, 6, 1], [5, 8, 1]]
    assert result['late']['lost'] == [[10, 12, 1]]
    assert [c['regions'] for c in result['late']['loss_checks'][15]] == [1, 0]

    def fields(d):
        return {
            k: v for k, v in d.items() if k not in ('input_attribution', 'estimate')
        }

    saved = json.loads(
        gzip.decompress((study.CASE / 'moving_throat_results_v1.json.gz').read_bytes())
    )
    assert saved['protocol_sha256'] == study.PROTOCOL
    assert saved['input_sha256'] == study.INPUT
    for name in ('early', 'late'):
        assert fields(saved[name]) == json.loads(json.dumps(fields(result[name])))
        for key in (*study.METHODS, 'two_probes'):
            assert saved[name]['estimate'][key] == json.loads(
                json.dumps(result[name]['estimate'][key])
            )
