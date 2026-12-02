"""End-to-end and transverse passage in a repeated six-carbon unit."""

from itertools import product

import numpy as np
import pytest

import topomt as tpm
from docs.content.benchlab.synthetic.parallel_passages import study


def test_parallel_passages_repeats_the_original_unit(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    first = tpm.systems['separated_gates']['separated_gates.pdb']
    repeated = tpm.systems['parallel_passages']['parallel_passages.pdb']
    original_atoms = [s for s in first.read_text().splitlines() if s.startswith('ATOM')]
    atoms = [s for s in repeated.read_text().splitlines() if s.startswith('ATOM')]
    assert atoms[:6] == original_atoms
    _, xyz, radii = study.load_input()
    expected = {tuple(p + [0, dy, 0]) for p, dy in product(xyz[:6], (-4, 0, 4))}
    np.testing.assert_allclose(xyz, xyz.round(), rtol=0, atol=1e-14)
    assert {tuple(p) for p in xyz.round()} == {tuple(np.round(p)) for p in expected}
    assert len(xyz) == len(atoms) == 16
    np.testing.assert_allclose(radii, 1.7)


@pytest.mark.parametrize(('radius', 'count'), [(1.0, 1), (1.4, 2)])
def test_parallel_passages_physical_reference(radius, count):
    result = study.reference(radius)
    assert result['regions'] == count
    assert result['cell_regions'] == dict.fromkeys(study.CELLS, count)
    assert result['cell_crossings'] == dict.fromkeys(study.CELLS, count == 1)
    assert result['along'] == {'left': True, 'right': True}
    assert result['across'] is (count == 1)
    assert result['free_segments'] == {'left': True, 'right': True}
    assert all(result['end_patches'])
    if count == 2:
        left_start, left_end, right_start, right_end = result['end_patches']
        assert left_start == left_end and right_start == right_end
        assert left_start != right_start
        assert sorted(result['patches_per_region']) == [1, 1]


def test_central_faces_have_finite_delaunay_neighbors():
    result = study.native_result(1.4)
    assert set(result['named_cells']) == set(study.CELLS)
    assert set(result['flat_cells']).isdisjoint(
        {tuple(sorted(s)) for s in study.CELLS.values()} | {(1, 2, 3, 4), (1, 2, 5, 6)}
    )
    assert set(result['outer_neighbors']) == {
        (1, 3, 5),
        (2, 3, 5),
        (1, 4, 6),
        (2, 4, 6),
    }
    for face, neighbor in result['outer_neighbors'].items():
        assert set(face) < set(neighbor)
        assert max(neighbor) > 6
