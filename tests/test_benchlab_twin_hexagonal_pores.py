"""Two hexagonal lumens with a covered common wall and retained interior atoms."""

import numpy as np

import topomt as tpm
from docs.content.benchlab.synthetic.twin_hexagonal_pores import study


def test_hexagonal_walls_enclose_the_original_array(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    original = tpm.systems['parallel_passages']['parallel_passages.pdb']
    pdb = tpm.systems['twin_hexagonal_pores']['twin_hexagonal_pores.pdb']
    original_rows = [
        r for r in original.read_text().splitlines() if r.startswith('ATOM')
    ]
    rows = [r for r in pdb.read_text().splitlines() if r.startswith('ATOM')]
    assert len(rows) == 128 and rows[:16] == original_rows
    xyz, radii = study.spheres()
    np.testing.assert_allclose(radii, 1.7)
    left, right = study.wall_rings(xyz)
    assert len(left) == len(right) == 12
    assert len(set(map(tuple, left)) & set(map(tuple, right))) == 3
    assert 3.05 < study.wall_cover_bound(xyz) < 3.06


def test_complete_reference_for_the_two_pores():
    ref = study.reference()
    assert (ref['regions'], ref['patches']) == (2, 4)
    assert sorted(ref['patches_per_region']) == [2, 2]
    assert len(set(ref['end_patches'])) == 4 and None not in ref['end_patches']
    assert ref['along'] == ref['straight'] == ref['around'] == [True, True]
    assert ref['across'] is False


def test_dfnd_separates_the_named_lumens():
    native = study.native_result()
    assert native['surviving_cells'] == {'A': True, 'B': False, 'C': True, 'D': False}
    assert native['same_component'] is False
    assert native['boundary_status'] == 'resolved' and native['patches'] == 4
    assert native['families'] == {'channel': 2, 'pocket': 12}
    assert native['public_families']['Channel'] == 2
    assert native['public_families']['OpenConcavity'] == 12
    for row in native['lumens'].values():
        assert (row['native_family'], row['public_class'], row['exterior_links']) == (
            'channel',
            'Channel',
            2,
        )
