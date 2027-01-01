import json
from fractions import Fraction as F

from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.escape_maxima import encloses_witness
from devtools.benchlab.slotted_trench_reference import CASE, ROOT
from devtools.benchlab.static_morphology_closeout import coverage_bounds
from devtools.benchlab.synthetic_inventory import inventory

ARCHIVES = {
    'shallow': '7654ee4c6c1f169ac57a1855436d522d70708b17935a2bae8d36661bf75b773c',
    'deep': '8013600167331555cb1941804f5d925c55cc639084d0fd70503601b1e54b1812',
    'boundary': 'fc20ebd6a08def8b703cdeb71a72d6104bb6d43f589b3184705df42d5b50e472',
    'slot': '6ccb509a1842ef829b75fb41b47ca4d3487407526abfd74e6e2b5c6066c57911',
    'slot_closed': 'b3c8b3e8e4d259ac3049863d98969bf12a301b97fbe6ac6ecb364e010cc8be53',
    'recesses': '9c3e0423df722cf9b1c4552644afec8ad6fe31afa890b9c0fa5028c7d2afafe7',
}


def test_slab_coverage_and_remainder_are_separate_interval_claims():
    result = coverage_bounds((F(8), F(9)), (F(1), F(2)), (F(10), F(10)))
    assert result == {
        'inside_fraction': ['4/5', '9/10'],
        'unmeasured_fraction': ['1/10', '1/5'],
        'positive_unmeasured': True,
    }


def test_no_measured_remainder_does_not_change_the_volume_denominator():
    result = coverage_bounds((F(4), F(5)), (F(0), F(0)), (F(4), F(5)))
    assert result['inside_fraction'] == ['1', '1']
    assert result['unmeasured_fraction'] == ['0', '0']
    assert not result['positive_unmeasured']


def test_exact_clearance_maximum_requires_surrounding_sites_in_three_dimensions():
    def vectors(rows):
        return [tuple(map(F, p)) for p in rows]

    assert encloses_witness(vectors([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]))
    assert not encloses_witness(vectors([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)]))
    assert not encloses_witness(vectors([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, 0, 1)]))


def _replay(name: str) -> dict:
    return _read(CASE / f'closeout_{name}_v1.json.gz', ARCHIVES[name])


def test_shape_and_trapping_are_distinct_with_unassigned_end_volumes():
    shallow, deep, equality = (_replay(k) for k in ('shallow', 'deep', 'boundary'))
    for row in (shallow, deep, equality):
        assert row['slab']['positive_unmeasured']
        assert F(row['slab']['inside_fraction'][1]) < F(4, 5)
        assert row['parent_type'] == 'pocket'
        roles = row['source_atom_roles']
        assert set(roles['support_atom_indices']) < set(roles['wall_atom_indices'])
        assert roles['wall_atom_indices'] == roles['contactable_atom_indices']
    assert shallow['local_shape'] == 'groove_candidate'
    assert shallow['clearance_extrema']['status'] == 'no_trapping'
    assert deep['local_shape'] == 'cleft_candidate'
    assert equality['local_shape'] == 'unresolved'
    for row, count in ((deep, 12), (equality, 4)):
        assert len(row['clearance_extrema']['maxima']) == count
        witness = row['closed_roof_witness']
        assert witness['probe_nm'] == '25/64' and witness['roof_covered']
        assert (witness['before'], witness['after']) == ('pocket', 'void')


def test_slot_closure_and_symmetric_recesses_keep_distinct_roles():
    slot, closed, recesses = (_replay(k) for k in ('slot', 'slot_closed', 'recesses'))
    assert slot['probe_nm'] == '1/8' and len(slot['opening_ids']) == 6
    assert closed['probe_nm'] == '5/32' and closed['opening_ids'] == []
    assert closed['parent_type'] == 'void'
    assert recesses['lateral']['enclosed_descendants'] == ['VOI-1']
    assert recesses['paired']['enclosed_descendants'] == ['VOI-1', 'VOI-2']
    assert recesses['paired']['original_openings'] == [1]


def test_synthetic_inventory_preserves_prior_inputs_when_adding_studies():
    checked = inventory()
    record = ROOT / 'devguide/evidence/static_synthetic_inventory_2026_12_31.json'
    previous = json.loads(record.read_text())
    # Keep the dated inventory immutable. Each new public download must be
    # traceable to an originally unmatched input, with its original hash.
    added = {
        'blind_well_d8_r6',
        'blind_well_d12_r6',
        'tetrahedron_void',
        'surface_cleft',
        'surface_funnel',
        'pathological_pocket_in_pocket',
        'hollow_sphere_void',
        'hollow_sphere_pocket',
        'hollow_sphere_leaky',
        'pathological_undersampled_sphere',
        'two_openings_open',
        'onion_shells_3',
        'pathological_star_void',
        'two_chambers_septum',
        'swiss_cheese_sparse',
        'packed_blob_dense',
        'pathological_packed_blob_loose',
        'tetrahedron_spike',
        'tetrahedron_spike_2',
        'two_blocks_fused',
        'two_blocks_interface',
        'two_blocks_interface_slabs',
        'two_blocks_interface_wide_gap',
        'three_blocks_interface',
        'interface_pocket',
        'interface_pocket_open',
    }
    pages = {f'docs/content/benchlab/synthetic/{case}/index.md' for case in added}
    for key in ('navigable_study_indices', 'study_table_pages'):
        assert set(checked[key]) == set(previous[key]) | pages
    for case in added:
        name = f'{case}.pdb'
        target = f'docs/content/benchlab/synthetic/{case}/index.md'
        assert name in previous['unresolved_catalogue_entries']
        assert checked['catalogue_entries'][name]['study_source_links'] == [target]
        assert (
            checked['catalogue_entries'][name]['sha256']
            == previous['catalogue_entries'][name]['sha256']
        )
    assert set(checked['unresolved_catalogue_entries']) == set(
        previous['unresolved_catalogue_entries']
    ) - {f'{case}.pdb' for case in added}
    for name, entry in previous['catalogue_entries'].items():
        if name.removesuffix('.pdb') not in added:
            assert checked['catalogue_entries'][name] == entry
    entries = checked['catalogue_entries']
    a, b = [entries[f'pathological_thin_tube{s}.pdb'] for s in ('', '_r25')]
    assert a['centers_sha256'] == b['centers_sha256']
    assert a['centers_and_elements_sha256'] != b['centers_and_elements_sha256']


def test_synthetic_inventory_follows_benchlab_catalogue_downloads():
    checked = inventory()
    entries = checked['catalogue_entries']
    cases = {
        'pathological_deep_narrow_well.pdb': 'deep_narrow_well',
        'pathological_long_pore.pdb': 'long_pore',
        'pocket_intruder_open.pdb': 'pocket_intruder',
        'pocket_intruder_sealed.pdb': 'pocket_intruder',
    }
    for pdb, study in cases.items():
        assert entries[pdb]['study_source_links'] == [
            f'docs/content/benchlab/synthetic/{study}/index.md'
        ]
        assert pdb in checked['candidates_from_index_or_pdb']
        assert pdb not in checked['unresolved_catalogue_entries']

    reference = (
        ROOT / 'docs/content/benchlab/synthetic/deep_narrow_well/reference_v1.json'
    )
    assert (
        entries['pathological_deep_narrow_well.pdb']['sha256']
        == json.loads(reference.read_text())['pdb_sha256']
    )
    assert 'pathological_thin_tube.pdb' in checked['unresolved_catalogue_entries']
