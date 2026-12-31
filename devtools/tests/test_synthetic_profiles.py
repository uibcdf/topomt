"""Check source identity separately from geometry, classification and packaging."""

import json
from collections import Counter
from fractions import Fraction as F

import pytest

from devtools.benchlab import synthetic_profiles as profiles
from devtools.benchlab.synthetic_inventory import CATALOG, ROOT


def test_every_catalogue_source_has_one_reviewed_disposition():
    report = profiles.reconcile()
    assert report == json.loads(profiles.RECORD.read_text())
    rows = report['sources']
    assert set(rows) == {p.stem for p in CATALOG.glob('*.pdb')}
    assert Counter(r['route'] for r in rows.values()) == {
        'study': 46,
        'received_well': 2,
        'analytic': 1,
        'alias': 1,
        'pending': 23,
    }
    assert len({r['profile_sha256'] for r in rows.values()}) == 72
    for row in rows.values():
        if row['route'] in ('pending', 'alias'):
            assert 'study' not in row
        else:
            assert (ROOT / row['study']).is_file()
    old = rows['pathological_thin_tube']
    new = rows['pathological_thin_tube_r25']
    assert old['canonical'] == 'pathological_thin_tube_r25'
    assert old['profile_sha256'] == new['profile_sha256']
    assert old['sha256'] != new['sha256']
    assert rows['surface_cleft']['route'] == 'pending'
    assert (
        rows['pocket_intruder_open']['study'] == rows['pocket_intruder_sealed']['study']
    )
    assert rows['tetrahedron_void']['study'].endswith('/tetrahedron_void/index.md')


def test_alias_requires_indexed_coordinates_and_explicit_source_identity():
    raw = (CATALOG / 'pathological_thin_tube.pdb').read_bytes()
    canonical = (CATALOG / 'pathological_thin_tube_r25.pdb').read_bytes()
    profiles.check_alias(raw, canonical)
    rows = canonical.splitlines(keepends=True)
    rows[0], rows[1] = rows[1], rows[0]
    with pytest.raises(ValueError):
        profiles.check_alias(raw, b''.join(rows))
    with pytest.raises(ValueError):
        profiles.check_alias(raw, canonical.replace(b'AR', b'HE'))


@pytest.mark.parametrize(
    'depth, count, regions, hops', [(8, 172, 60, 10), (12, 209, 75, 12)]
)
def test_larger_wells_bind_archived_rational_inputs_to_public_openings(
    depth, count, regions, hops
):
    case = f'blind_well_d{depth}_r6'
    record = profiles.well_reference(case)
    assert (record['n_components'], record['n_boundary_patches']) == (1, 1)
    result = profiles.receive(case, 1.4)
    assert result['atoms'] == count
    assert result['components'] == result['openings'] == 1
    assert result['public'] == {'pocket': 1, 'mouth': 1}
    assert (result['regions'], result['depth']) == (regions, hops)


@pytest.mark.parametrize(
    'probe, counts, public',
    [
        (1.4, (1, 4), {'percolating': 1}),
        (1.65, (1, 0), {'void': 1}),
        (1.85, (0, 0), {}),
    ],
)
def test_four_argon_centers_distinguish_physical_openings_from_mouth_objects(
    probe, counts, public
):
    assert profiles.tetrahedron_reference(F(str(probe))) == counts
    result = profiles.receive('tetrahedron_void', probe)
    assert (result['components'], result['openings']) == counts
    assert result['public'] == public


@pytest.mark.parametrize(
    'case, expected',
    [
        ('blind_well_d8_r6', ['1 60 10']),
        ('blind_well_d12_r6', ['1 75 12']),
        ('tetrahedron_void', ['1.4 percolating 4', '1.65 void 0']),
    ],
)
def test_profile_examples_work_with_only_the_downloaded_pdb(
    case, expected, tmp_path, monkeypatch, capsys
):
    source = profiles.STUDIES / case / 'index.md'
    example = source.read_text().split('```python\n')[1].split('```')[0]
    pdb = CATALOG / f'{case}.pdb'
    (tmp_path / pdb.name).write_bytes(pdb.read_bytes())
    monkeypatch.chdir(tmp_path)
    exec(compile(example, str(source), 'exec'), {})
    assert capsys.readouterr().out.strip().splitlines() == expected
