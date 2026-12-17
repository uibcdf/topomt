"""Challenge whole-region and transverse Y supports separately."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.y_cut_extent import directions, first_pair, free_bounds
from topomt.dfnd.core.probe_regions import ProbeAtlas


def test_free_extent_excludes_the_solid_corner_and_reaches_a_sphere_limit():
    # At x = 1 - t the farthest point from the x vertex is sqrt(2)*t away.
    atlas = ProbeAtlas(
        [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)], [F(1, 16)] * 4, F(1, 16)
    )
    bounds = free_bounds(atlas, (0, 1, 2, 3))
    for lo, hi in bounds:
        assert lo.lower == lo.upper == 0
        assert hi.upper < 1
        assert (1 - hi.upper) ** 2 <= F(1, 128) <= (1 - hi.lower) ** 2
        assert hi.upper - hi.lower < F(1, 10**10)


def test_never_attribute_a_whole_carrier_to_one_of_two_free_pieces():
    # An external site centered on a narrow tetrahedron splits it in two.
    xyz = [(-2, 0, 0), (2, 0, 0), (0, F(1, 4), 0), (0, 0, F(1, 4)), (0, 0, 0)]
    atlas = ProbeAtlas(xyz, [F(1, 16)] * 4 + [F(1, 2)], F(1, 16))
    assert len(atlas.support((0, 1, 2, 3)).pieces) == 2
    with pytest.raises(ValueError, match='one free'):
        free_bounds(atlas, (0, 1, 2, 3))


def test_seed_displacements_must_have_three_distinct_unambiguous_directions():
    center = (0, 0, 0)
    assert directions(center, {1: (2, 0, 0), 2: (-3, 1, 0), 3: (1, 2, 0)}) == {
        1: (1, 0, 0),
        2: (-1, 0, 0),
        3: (0, 1, 0),
    }
    for third in [(0, 0, 0), (1, 1, 0), (2, 1, 0)]:
        assert directions(center, {1: (2, 0, 0), 2: (-3, 1, 0), 3: third}) is None


def test_first_persistent_plane_retains_failures_and_disallows_isolated_success():
    def pieces(h):
        return 2 if h == 3 else 1

    # An equality at the edge of the non-arm support cannot certify a cut.
    result = first_pair(F(0), F(1), F(1), F(6), pieces)
    assert result['gate_nm'] == '4'
    assert [s['pieces'] for s in result['samples']] == [1, 2, 1, 1]
    assert first_pair(F(0), F(1), F(1), F(5), pieces)['gate_nm'] is None
    with pytest.raises(ValueError, match='spacing'):
        first_pair(F(0), F(0), F(1), F(5), pieces)


def test_volume_comparison_distinguishes_equal_size_disjoint_and_nested_boxes():
    from devtools.benchlab.y_cut_extent import compare_boxes
    from devtools.reference_validator.model import Box, point
    from devtools.reference_validator.verify._interval import _exact
    from devtools.reference_validator.verify.geometry import volume

    def box(a, b):
        return Box(point([a, 0, 0]), point([b, 1, 1]))

    a = box(0, 2)

    def measure(b):
        return _exact(volume(b))

    for b, delta in [(a, 0), (box(1, 3), 2), (box(0, 1), 1), (box(2, 4), 4)]:
        assert compare_boxes(a, b, measure) == _exact(delta)


def test_three_cuts_preserve_all_volume_including_the_detached_piece():
    from devtools.benchlab.y_cut_study import frozen

    graph, weights, candidates = frozen()
    assert len(graph['regions']) == len(weights) == 85
    assert sum(w.lower for w in weights.values()) > 78
    assert sum(w.upper for w in weights.values()) < 79
    assert [len(c['zones'][0]) for c in candidates.values()] == [31, 7, 8]
    for cut in candidates.values():
        ids = cut['zones'][0] + [v for g in cut['residual'] for v in g['regions']]
        assert sorted(ids) == sorted(weights)


def test_support_extrema_match_exhaustive_projection_on_the_two_landmarks():
    from devtools.benchlab.junction_reference import Y, input_profile
    from devtools.benchlab.route_enclosure import _projection_limits
    from devtools.benchlab.y_cut_study import frozen
    from devtools.reference_validator.verify._interval import _outward

    model, _ = input_profile(Y)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    offsets = {a.source_id: i for i, a in enumerate(model.atoms)}
    graph, _, _ = frozen()
    for row in graph['regions']:
        if row['id'] not in (20, 55):
            continue
        ids = tuple(sorted(offsets[i] for i in row['atom_indices']))
        cells = [
            (vertices, atlas.xyz[i], atlas.weights[i])
            for i, vertices in atlas.support(ids).cells.items()
        ]
        for i, limits in enumerate(free_bounds(atlas, ids)):
            axis = tuple(F(atlas.scale) if j == i else F(0) for j in range(3))
            full = _projection_limits(cells, (0, 0, 0), axis)
            assert limits == tuple(_outward(v, 96) for v in full)


def test_graph_difference_counts_both_unshared_parts_before_a_landmark_check():
    from devtools.benchlab.y_cut_study import compare_nodes, frozen

    _, weights, cuts = frozen()
    a, b = (set(cuts[k]['zones'][0]) for k in ('ascending_ties', 'descending_ties'))
    row = compare_nodes(a, b, weights)
    assert row['common'] == sorted(a & b)
    assert F(row['only_left_A3'][0]) > F(row['only_right_A3'][1]) > 0
    assert F(row['difference_A3'][0]) > F(row['only_left_A3'][1])


def test_integration_with_rational_planes_includes_the_rounding_shell():
    from devtools.benchlab.slab_exits import SlabExits
    from devtools.benchlab.y_cut_extent import volume_nm3
    from devtools.reference_validator.model import Box, Model, point
    from devtools.reference_validator.verify._interval import _exact, _pi
    from devtools.reference_validator.verify.geometry import volume

    domain = Box(point([-1] * 3), point([1] * 3))
    model = Model.from_spheres([[0, 0, 0]], [F(1, 8)], F(1, 8), domain=domain)
    box = Box(point([F(-2, 3)] * 3), point([F(1, 3)] * 3))
    result = volume_nm3(SlabExits(model), box)
    exact = _exact(volume(box)) - _pi(128) * _exact(F(1, 48))
    assert result.lower <= exact.lower <= exact.upper <= result.upper
    assert result.upper - result.lower < F(1, 10**9)


def test_saved_cut_receipts_and_distinct_location_and_separation_outcomes():
    import gzip
    import json
    from hashlib import sha256

    from devtools.benchlab import y_cut_study as study

    raw = (study.CASE / 'cut_extent_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '95c04897467a470b6498d6a5680eff3580c96a553f3cd092eb093eb3b2d77757'
    )
    saved = json.loads(gzip.decompress(raw))
    assert (
        saved['protocol_sha256']
        == study.PLAN
        == sha256((study.CASE / 'cut_protocol.md').read_bytes()).hexdigest()
    )
    assert saved['graph_sha256'] == study.SOURCE_SHA
    assert saved['volumes_sha256'] == study.VOLUME_SHA
    assert saved['cuts_sha256'] == study.CUTS
    assert saved['model_sha256'] == study.input_profile(study.Y)[0].digest
    assert saved['witnesses']['checked_node_witnesses'] == 85 and saved['planes'] == 27
    assert saved['public']['parent'] == 'CHA-1'
    assert sorted(saved['public']['mouths'].values()) == ['MOU-1', 'MOU-2', 'MOU-3']
    assert saved['bend']['arms'] == [[2, 2], []]
    assert all(saved['bend']['criteria'].values())
    graph, weights, cuts = study.frozen()
    positions = {r['id']: study._decode(r['witness_nm']) for r in graph['regions']}
    for key, cut in cuts.items():
        row = saved['cuts'][key]
        assert row['regions'] == cut['zones'][0]
        assert study._mean(positions, row['regions']) == study._decode(row['center_nm'])
        assert row['volume_A3'] == study._volume(
            study._sum(weights[i] for i in row['regions'])
        )
        for i, (low, high) in enumerate(row['limits_nm']):
            assert all(
                F(low[0]) <= positions[v][i] <= F(high[1]) for v in row['regions']
            )
        check = row['evaluation']
        assert check['origin_in_cut'] == (key == 'initial')
        assert all(check['distal_in_own_graph_arm'].values())
        assert check['criteria']['terminal_arms_at_both_bands']
        assert check['criteria']['physical_separation_at_inferred_center'] == (
            key == 'initial'
        )
        assert not check['criteria']['location_within_tolerance']
        assert not check['criteria']['all_tied_witnesses_within_tolerance']
        for spacing, grid in row['grids'].items():
            assert grid['status'] == 'connected' and grid['inside'] == [[]]
            assert grid['caps'] == {'1': [[1]], '2': [[2]], '3': [[3]]}
            assert grid['contains_origin'] and not any(grid['contains_distal'].values())
            for gate in grid['gates'].values():
                a, b = gate['samples'][-2:]
                assert a['pieces'] == b['pieces'] == 1
                assert a['level_nm'] == gate['gate_nm']
                assert (
                    F(gate['other_nm'])
                    < F(a['level_nm'])
                    < F(b['level_nm'])
                    < F(gate['opening_nm'])
                )
                assert F(b['level_nm']) - F(a['level_nm']) == study.SPACINGS[spacing]
    diffs = saved['box_differences']
    assert len(diffs) == 15
    changes = [F(d['difference_A3'][0]) for d in diffs if d['left'][0] == d['right'][0]]
    ties = [
        F(d['difference_A3'][1])
        for d in diffs
        if d['left'][1] == d['right'][1]
        and 'initial' not in (d['left'][0], d['right'][0])
    ]
    assert 0 < min(ties) <= max(ties) < min(changes)


def test_live_y_rebuilds_the_six_central_components_and_rejects_wrong_outlets():
    import gzip
    import json

    from devtools.benchlab import y_cut_study as study
    from devtools.benchlab.y_cut_extent import reconstruction

    saved = json.loads(
        gzip.decompress((study.CASE / 'cut_extent_v1.json.gz').read_bytes())
    )
    graph, _, _ = study.frozen()
    model, _ = study.input_profile(study.Y)
    data, public = study._receive(model, graph)
    assert json.loads(json.dumps(public)) == saved['public']
    slab = study.SlabExits(
        model, lambda p: study._opening(graph, study.locate(data, p))
    )
    for row in saved['cuts'].values():
        for grid in row['grids'].values():
            gates = {int(k): v for k, v in grid['gates'].items()}
            box, report = reconstruction(slab, gates)
            assert box is not None
            assert [list(map(str, p)) for p in (box.lower, box.upper)] == grid['box_nm']
            assert report['status'] == 'connected'
    first, second = gates[1], gates[2]
    gates[1], gates[2] = second, first
    assert reconstruction(slab, gates)[0] is None
    gates[1] = dict(second, gate_nm=None)
    assert reconstruction(slab, gates)[1]['status'] == 'missing_pair'
