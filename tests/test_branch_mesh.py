"""A contained site can change the graph while leaving the probe space fixed."""

import gzip
import json
from collections import Counter
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256

import pytest

from devtools.benchlab import branch_mesh as study
from devtools.benchlab import branch_mesh_check as check


def test_every_site_is_strictly_buried_at_both_radii():
    base, selected = study.models('original')
    assert len(base.atoms) == len(selected.atoms) == 131
    for name, (host, *_) in study.spec()['single_insertions'].items():
        a, b = study.models(name)
        assert a.atoms[:-1] == base.atoms
        assert b.atoms == a.atoms
        assert a.domain == base.domain == b.domain
        assert (a.probe, b.probe) == (Fraction(3, 32), Fraction(137, 1024))
        site = a.atoms[-1]
        assert study._squared(site.center, a.atoms[host].center) == Fraction(21, 4096)
        with pytest.raises(ValueError, match='contained'):
            study.check_site(base, replace(site, radius=Fraction(1, 8)), host)


def test_independent_cut_counts_keep_ties_and_parallel_links():
    # The other arm hangs off the first target and cannot give a cheaper partition.
    edges: dict[int, Counter] = {i: Counter() for i in range(7)}
    for i, j, n in [(0, 1, 3), (1, 2, 1), (2, 3, 3), (0, 4, 1), (4, 5, 2), (5, 6, 1)]:
        edges[i][j] = edges[j][i] = n
    assert study.enumerate_costs(edges, {0}, {3}, {1, 2}) == dict(free=1, a=3, b=3)
    assert study.enumerate_costs(edges, {0}, {3}, {1}) == dict(free=1, a=1, b=3)
    assert study.preference(3, 3) == 'unresolved'
    assert study.preference(1, 3) == 'inward'
    assert study.preference(3, 1) == 'outward'


def test_free_cut_counts_disjoint_routes_and_direct_contacts():
    edges: dict[int, Counter] = {i: Counter() for i in range(6)}
    for i, j, n in [
        (0, 3, 2),
        (0, 1, 1),
        (1, 3, 2),
        (0, 2, 1),
        (2, 3, 1),
        (1, 4, 2),
        (4, 5, 3),
    ]:
        edges[i][j] = edges[j][i] = n
    assert study.enumerate_costs(edges, {0}, {3}, {1, 2}) == dict(free=4, a=5, b=4)


@pytest.fixture(scope='module')
def replay():
    return study.run()


def test_baseline_matches_the_previous_walk_and_cut_archives(replay):
    result = replay['cases']['original']
    study.check_baseline(result)
    for arm, cost in [('east', (3, 3)), ('north', (3, 4))]:
        row = result['analysis'][arm]
        assert row['costs'] == dict(free=2, a=cost[0], b=cost[1])
        assert row['preference'] == study.preference(*cost)


def test_cut_count_checks_a_long_corridor_with_a_cheaper_internal_link():
    edges: dict[int, Counter] = {i: Counter() for i in range(23)}
    for i in range(22):
        edges[i][i + 1] = edges[i + 1][i] = 1 if i == 10 else 2
    assert study.enumerate_costs(edges, {0}, {22}, {10, 11}) == dict(free=1, a=2, b=2)


def test_mesh_replay_preserves_both_starting_laws_and_all_controls(replay):
    current = json.loads(json.dumps(replay))
    archive = check.results()
    for data in (current, archive):
        for row in data['cases'].values():
            refs = row.pop('scientific_attribution')['references']
            assert {'topomt.networkx', 'topomt.scipy', 'topomt.qhull'} <= {
                r['target'] for r in refs
            }
            for region in row['analysis'].values():
                assert region['free'].pop('scientific_attribution')['references']
                assert region['costs']['free'] == 2
    assert current == archive
    cases = archive['cases']
    assert all(
        row['analysis']['north']['local']
        != cases['original']['analysis']['north']['local']
        for name, row in cases.items()
        if name != 'original'
    )
    for name, side in [('north_inner', 'outward'), ('north_outer', 'inward')]:
        assert cases[name]['analysis']['east']['preference'] == side
        assert cases[name]['walk']['arms']['east']['preference'] == side


def test_reject_switching_anchors_or_moving_the_launch_volume():
    row = check.results()['cases']['east_inner']
    selection = check.parent_check()
    check.verify_launch(row['walk'], selection)
    wrong = deepcopy(row['walk'])
    wrong['arms']['north']['volume_nm3'] = ['1', '2']
    with pytest.raises(ArithmeticError, match='volume'):
        check.verify_launch(wrong, selection)
    wrong = deepcopy(row['walk'])
    wrong['owners']['north_1'], wrong['owners']['east_1'] = (
        wrong['owners']['east_1'],
        wrong['owners']['north_1'],
    )
    with pytest.raises(ArithmeticError, match='footprint'):
        check.verify_launch(wrong, selection)


def test_two_north_controls_retriangulate_the_same_empty_sphere_in_east():
    # Post-measurement diagnostic. The E1 sites admit multiple Delaunay
    # subdivisions even though neither added site belongs to this sphere.
    cases = check.results()['cases']
    sphere = {56, 58, 59, 61, 70, 72, 73, 75}
    center = study.point((Fraction(3, 8), 0, 0))
    cells = []
    for name in ('north_inner', 'north_outer'):
        base, _ = study.models(name)
        d2 = {a.source_id: study._squared(a.center, center) for a in base.atoms}
        assert min(d2.values()) == Fraction(5, 64)
        assert {i for i, d in d2.items() if d == Fraction(5, 64)} == sphere
        walk = cases[name]['walk']
        wet = {
            tuple(r['atoms'])
            for r in walk['regions'].values()
            if r['owner'] == walk['owners']['east_1']
        }
        assert len(wet) == 3 and all(set(cell) <= sphere for cell in wet)
        cells.append(wet)
    assert not cells[0].intersection(cells[1])


def test_frozen_reference_covers_every_witness_and_no_method_passes():
    raw = (study.CASE / 'branch_mesh_checks_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '39e95c535acf92bc22b92d6ea4d6c1a6e9c1234a404c887f1f7635c242926ef6'
    )
    reference = json.loads(gzip.decompress(raw))
    assert reference['results_sha256'] == check.RESULTS
    cases = check.results()['cases']
    for key, counts in [('open', (1, 4)), ('selection', (9, 0))]:
        level = reference['levels'][key]
        proof = level['proof']
        assert (proof['regions'], proof['openings']) == counts
        for name, row in cases.items():
            source = row['witnesses'][key]
            locations = level['locations'][name]
            owners = {f'node_{i}': v[0] for i, v in source['nodes'].items()}
            patches = [f'patch_{i}' for i in source['patches']]
            if key == 'selection':
                owners.update(row['walk']['owners'])
            assert set(locations) == set(owners) | set(patches)
            check.check_incidence(
                dict(
                    region_owners=owners,
                    hull_patches=patches,
                    openings=source['openings'],
                ),
                dict(proof, locations=locations),
            )
    for arm, score in reference['scores'].items():
        assert score['target'] == ('outward' if arm == 'east' else 'inward')
        for method in ('analysis', 'walk'):
            assert set(score[method]['votes']) == set(cases)
            assert not score[method]['passes']
