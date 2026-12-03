"""Compare single ownership of strict supports with mesh-order DFND."""

from collections import Counter
from fractions import Fraction
from types import SimpleNamespace

import numpy as np
import pytest

from topomt.dfnd import region_graph
from topomt.dfnd.core.probe_regions import ProbeAtlas


def test_compiled_context_requires_an_explicit_positive_worker_count(tmp_path):
    from devtools.benchlab.rust_clipping import native_clipping

    with pytest.raises(ValueError, match='positive'):
        with native_clipping(tmp_path / 'unused.so', workers=0):
            pytest.fail('An invalid worker count reached the loader')


def test_protein_replay_detects_dry_changes_even_if_the_wet_digest_matches():
    import json

    from devtools.benchlab import protein_shared_faces as driver

    records = driver.ROOT / 'devguide/DFND/corrections'
    pilot = json.loads((records / 'protein_pilot_2026_12_02.json').read_text())
    row = dict(pilot['systems']['1crn'], system='1crn')
    dry = json.loads((records / 'protein_dry_prefilter_2026_12_02.json').read_text())
    row.update(dry['systems']['1crn']['expected'])
    driver._check_record(row)
    with pytest.raises(ValueError, match='dry_sha256'):
        driver._check_record(dict(row, dry_sha256='0' * 64))


def test_each_boundary_is_built_once_across_batches_with_identical_seam_graph(
    monkeypatch,
):
    from devtools.benchlab.dfn_frame_workers import shared_partitions

    xyz = np.array(
        [(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0), (0, 0, 1), (0, 0, -1)],
        dtype=float,
    )
    net = SimpleNamespace(
        atom_coords=xyz,
        atom_radii=np.full(6, 0.1),
        atom_indices_map=np.arange(6),
        tetra_atoms=np.array([(0, 1, 2, 4), (0, 2, 3, 4), (0, 1, 3, 5), (1, 2, 3, 5)]),
    )
    expected = region_graph.build_region_graph(net, 0.0)
    assert len(expected['seams']) == 4
    calls = Counter()
    original = ProbeAtlas._build

    def track(atlas, ids):
        calls[ids] += 1
        return original(atlas, ids)

    monkeypatch.setattr(ProbeAtlas, '_build', track)
    monkeypatch.setattr(
        region_graph,
        '_cell_partitions',
        lambda atlas, rows: shared_partitions(atlas, rows, batch_size=1),
    )
    assert region_graph.build_region_graph(net, 0.0) == expected
    assert calls and max(calls.values()) == 1


def test_spatial_worker_blocks_preserve_mesh_ids_after_scattering():
    from devtools.benchlab.dfn_frame_workers import spatial_blocks

    atlas = ProbeAtlas([(x, 0, 0) for x in (0, 12, 3, 20, 5, 15, 30, 40)], [1] * 8, 0)
    rows = np.array([(7, 6, 5, 3), (0, 1, 2, 4), (3, 4, 5, 6), (0, 1, 2, 5)])
    blocks = spatial_blocks(atlas, rows)
    assert [sorted(map(int, b)) for b in blocks] == [[1, 3], [0, 2]]
    assert sorted(i for group in blocks for i in group) == list(range(len(rows)))


def test_planned_spatial_cell_retains_a_fifth_atom_and_a_sealed_region():
    from devtools.benchlab.dfn_frame_workers import shared_partitions

    xyz = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1), (0, 0, 2))
    for fifth, expected_rule, regions in (
        (Fraction(1, 4), 'star', 1),
        (Fraction(17, 8), 'spatial', 0),
    ):
        atlas = ProbeAtlas(xyz, [Fraction(23, 16)] * 4 + [fifth], Fraction(1, 4))
        rows = [(0, 1, 2, 3)]
        control = list(region_graph._cell_partitions(atlas, rows))
        actual = list(
            shared_partitions(
                ProbeAtlas(xyz, [Fraction(23, 16)] * 4 + [fifth], Fraction(1, 4)), rows
            )
        )
        assert actual == control
        _, _, rule, pieces = actual[0]
        assert rule == expected_rule and len(pieces) == regions
        assert all(not ports for _, ports in pieces)


@pytest.mark.parametrize('size', [2, 3, 4])
def test_weighted_support_locations_match_exhaustive_sites_at_rational_points(size):
    from random import Random

    from topomt.dfnd.core.probe_regions import PowerSupport

    rng = Random(12107)
    for sample in range(8):
        # Large translations exercise cancellation. A duplicate vertex with a
        # different weight competes with three extra atoms on either side.
        shift = 2**77 if sample % 2 else -17
        corners = [(0, 0, 0), (12, 0, 0), (2, 9, 0), (1, 1, 7)]
        extra = [tuple(rng.randint(-3, 11) for _ in range(3)) for _ in range(3)]
        xyz = [
            (x + shift, y - shift, z + shift)
            for x, y, z in corners + extra + corners[:1]
        ]
        radii = [Fraction(rng.randint(1, 10), 3) for _ in xyz]
        atlas = ProbeAtlas(xyz, radii, Fraction(1, 2**53))
        ids = tuple(range(size))
        points = tuple(atlas.xyz[i] for i in ids)
        values = {i: tuple(atlas.power(p, i) for p in points) for i in atlas.sites}
        reference = PowerSupport(atlas, points, values, size == 4)
        support = atlas.support(ids)
        assert support.pieces == reference.pieces
        if support.pieces:
            assert support.cells == reference.cells
            assert support.labels == reference.labels
        for _ in range(6):
            weights = [rng.randint(1, 9) for _ in ids]
            probe_center = tuple(
                Fraction(sum(w * p[d] for w, p in zip(weights, points)), sum(weights))
                for d in range(3)
            )
            if min(atlas.power(probe_center, i) for i in atlas.sites) <= 0:
                with pytest.raises(ValueError):
                    support.locate(probe_center)
            else:
                assert support.locate(probe_center) == reference.locate(probe_center)


def test_homogeneous_center_preserves_equal_powers_for_both_orientations():
    atlas = ProbeAtlas(
        [(0, 0, 0), (7, 0, 0), (1, 3, 0), (2, 1, 5)], [1, 2, 3, 2], Fraction(1, 2**78)
    )
    for ids in ((0, 1, 2, 3), (0, 2, 1, 3)):
        numerator, den = atlas._center_numerators(ids)
        assert den > 0 and all(isinstance(x, int) for x in numerator)
        q = tuple(Fraction(x, den) for x in numerator)
        assert len({atlas.power(q, i) for i in ids}) == 1


def test_atomic_support_replay_distinguishes_vertex_numbering_and_owner_geometry():
    from devtools.benchlab.atomic_supports import geometry_record

    a, b = (0, 0, 0, 1), (1, 0, 0, 3)

    def sample(points, cell, labels):
        support = SimpleNamespace(
            geometry=lambda: ([4], (points, [cell], labels)), witnesses=lambda: [a]
        )
        return geometry_record([((0, 1), support)])

    original = sample([a, b], [0, 1], [(0, 0), (1, 0)])
    reordered = sample([b, a], [1, 0], [(1, 1), (0, 1)])
    assert original['geometry_sha256'] == reordered['geometry_sha256']
    assert original['raw_sha256'] != reordered['raw_sha256']
    changed = sample([a, (1, 0, 0, 4)], [0, 1], [(0, 0), (1, 0)])
    assert original['geometry_sha256'] != changed['geometry_sha256']
