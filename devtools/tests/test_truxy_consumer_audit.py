"""Protect the measurement boundary of the isolated 5CNA receiving audit."""

import json
from itertools import count
from pathlib import Path
from types import SimpleNamespace

import pytest

from devtools.benchlab import truxy_consumer_audit as audit


def test_partition_timer_excludes_consumer_work_and_preserves_order(monkeypatch):
    clock = count()
    monkeypatch.setattr(audit, 'perf_counter', clock.__next__)
    meter = audit._Meter()
    rows = [(5, 6), (3, 7)]
    iterator = meter.stream(iter, 'partitions')(rows)
    assert next(iterator) == rows[0]
    for _ in range(10):
        next(clock)
    assert list(iterator) == rows[1:]
    assert meter.calls['partitions'] == 2
    assert meter.seconds['partitions'] == 2


def test_meter_does_not_replace_results_or_hide_failures():
    meter = audit._Meter()
    item = SimpleNamespace()
    measured = meter.timed(lambda values: values[0], 'first')
    assert measured([item]) is item
    with pytest.raises(IndexError):
        measured([])
    assert meter.calls['first'] == 1


def test_support_reuse_compares_ordered_sites_and_keeps_the_cell_rule():
    prior = audit._Meter()
    prior.timed(lambda *args: True, '_build')(None, (1, 3, 5))
    query = audit._Meter()
    query.compare(prior, {(1, 3, 4, 5): 'visible_faces'})
    build = query.timed(lambda *args: True, '_build')
    for key in ((1, 3, 5), (1, 3, 4, 5), (5, 3, 1)):
        build(None, key)
    assert query.calls['seen_face'] == 1
    assert query.calls['new_face'] == 1
    assert query.calls['new_visible_faces'] == 1
    assert query.calls['_build'] == 3
    query.reset()
    build(None, (1, 3, 5))
    assert query.calls['seen_face'] == 1
    assert query.calls['_build'] == 1


def test_receipt_checks_the_complete_ordered_reports_and_reader():
    receipt = dict(
        phase='query',
        n=153,
        unique=137,
        incidences=272,
        patches=199,
        proofs={'reports': audit.REPORTS},
    )
    audit._check(receipt)
    for bad in ({'proofs': {'reports': 'other'}}, {'incidences': 271}, {'n': 137}):
        with pytest.raises(ValueError):
            audit._check(receipt | bad)


def test_saved_receiving_counts_and_public_reports():
    evidence = Path(__file__).resolve().parents[2] / 'devguide' / 'evidence'
    saved = json.loads((evidence / 'truxy_consumer_audit_2026_12_27.json').read_text())
    assert saved['schema'] == 'topomt.truxy-consumer-audit/1'
    source, mesh, cut, construction, carriers, *reads, final = saved['records']
    assert source['driver'] == audit.DRIVERS['capture5']
    inventory = cut['signature']['inventory']
    assert inventory['dry_edges'] == 93028
    assert inventory['wet_nodes'] == 4913
    stats = construction['profile']
    counts = stats['counts']
    rules = ('power_bound', 'star', 'visible_faces', 'spatial')
    assert sum(counts[k] for k in rules) == mesh['cells'] == inventory['cells']
    assert sum(counts[f'support_{n}'] for n in (2, 3, 4)) == stats['calls']['_build']
    assert carriers['split_rules'] == {'spatial': 19, 'visible_faces': 399}
    assert len(reads) == 2
    for row in reads:
        audit._check(row)
        assert row['profile']['calls']['new_visible_faces'] == 44
    assert final['unchanged']
