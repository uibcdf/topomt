"""Check connected probe space on the frozen near-planar argon sheet."""

from fractions import Fraction

import pytest

from docs.content.benchlab.synthetic.sliver_sheet import reference, study


@pytest.mark.parametrize(('probe', 'regions', 'openings'), [(0.5, 25, 50), (1.4, 0, 0)])
def test_exact_sheet_reference(probe, regions, openings):
    centers = reference.read_centers_nm()
    result = reference.certify(
        centers, reference.ATOM_RADIUS_NM, Fraction(str(probe)) / 10
    )
    assert (len(result.regions), result.openings) == (regions, openings)


def test_shared_faces_preserves_sheet_regions_and_mouth_ownership():
    positive = study.inspect(study.run(0.5), 0.5)
    assert (positive['channels'], positive['mouths']) == (25, 50)
    assert positive['checked_region_witnesses'] >= 25
    assert positive['checked_hull_patch_witnesses'] >= 50

    excluded = study.inspect(study.run(1.4), 1.4)
    assert (excluded['channels'], excluded['mouths']) == (0, 0)
    assert excluded['dry_tetrahedra'] == excluded['solid_tetrahedra'] > 0


def test_reversing_pdb_rows_preserves_sheet_mouth_ownership(tmp_path):
    rows = reference.PDB.read_text().splitlines()
    atoms = [row for row in rows if row.startswith('HETATM')]
    trailer = [row for row in rows if not row.startswith('HETATM')]
    reordered = tmp_path / reference.PDB.name
    reordered.write_text('\n'.join([*reversed(atoms), *trailer]) + '\n')

    result = study.inspect(study.run(0.5, reordered), 0.5, reversed_rows=True)
    assert (result['channels'], result['mouths']) == (25, 50)
