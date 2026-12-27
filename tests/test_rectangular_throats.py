"""Test a reserved boundary with one, two tied or two unequal throats."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise
from math import inf, nextafter

import pytest

from devtools.benchlab import rectangular_registration as registry
from devtools.benchlab import rectangular_throats as study
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.motif_qualification import _capture
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import point_is_free


@pytest.mark.parametrize('case', ['single', 'tied', 'unequal'])
def test_transverse_limit_and_side_coverage(case):
    source = study.model(case)
    assert source.probe == F(39, 256)
    assert set(source.domain.vertices) <= {a.center for a in source.atoms}
    assert [a.source_id for a in source.atoms] == list(range(len(source.atoms)))
    xs = sorted({a.center[0] for a in source.atoms})
    assert xs == [
        F(x, 256) for x in ([-64, 16, 80] if case == 'single' else [-64, -16, 16, 80])
    ]
    gap = max(b - a for a, b in pairwise(xs))
    assert (gap / 2) ** 2 + F(64, 256) ** 2 < min(
        (a.radius + source.probe) ** 2 for a in source.atoms
    )
    limits = []
    for x in xs:
        ring = [a for a in source.atoms if a.center[0] == x]
        assert len(ring) == 4
        assert {a.center[1:] for a in ring} == {
            (F(y, 256), F(z, 256)) for y in (-48, 48) for z in (-64, 64)
        }
        (radius,) = {a.radius for a in ring}
        limit = F(80, 256) - radius
        assert all(
            (a.center[0] - x) ** 2 + F(80, 256) ** 2 > (a.radius + limit) ** 2
            for a in source.atoms
            if a.center[0] != x
        )
        limits.append(256 * limit)
    assert (
        limits
        == {
            'single': [42, 40, 41],
            'tied': [42, 40, 40, 41],
            'unequal': [42, 41, 40, 41],
        }[case]
    )


@pytest.mark.parametrize(
    ('case', 'sequence'),
    [
        ('single', ['2', '2', '11', '10', '00', '00']),
        ('tied', ['2', '2', '101', '100', '00', '00']),
        ('unequal', ['2', '2', '11', '11', '100', '000', '00']),
    ],
)
def test_independent_closures_and_measured_rooms(case, sequence):
    reference = study.reference(case)
    assert reference == registry.references()[case]
    rows = reference['sweep']
    assert [
        ''.join(str(len(r['outlets'])) for r in row['rooms']) for row in rows
    ] == sequence
    assert [F(row['probe_nm']) for row in rows] == [
        F(39, 256),
        F(nextafter(40 / 256, -inf)),
        F(40, 256),
        *([F(nextafter(41 / 256, -inf))] if case == 'unequal' else []),
        F(41, 256),
        F(42, 256),
        F(43, 256),
    ]
    for row in rows:
        probe = F(row['probe_nm'])
        assert row['rooms'][0]['cores'][0] == 'left'
        assert row['rooms'][-1]['cores'][-1] == 'right'
        if probe < F(42, 256):
            assert 'west' in row['rooms'][0]['outlets']
        if probe < F(41, 256):
            assert 'east' in row['rooms'][-1]['outlets']
    if case == 'unequal':
        assert rows[2]['rooms'][0]['cores'] == ['left', 'middle']
        assert rows[-2]['rooms'][1] == {'cores': ['middle'], 'outlets': []}
    assert len(reference['parts']) == (2 if case == 'single' else 3)
    for part in reference['parts']:
        assert part['regions'] == 1 and part['openings'] == 2
        assert (
            part['locations']['start']['opening'] != part['locations']['end']['opening']
        )
        lo, hi = map(F, part['volume_nm3'])
        assert 0 < lo <= hi and hi - lo <= F(1, 10**9)
    for portal in reference['portals']:
        lo, hi = map(F, portal['area_nm2'])
        assert 0 < lo <= hi and hi - lo <= F(1, 10**12)


@pytest.mark.parametrize('case', ['single', 'tied', 'unequal'])
def test_registration_and_refusal_on_the_captured_channel(case):
    result = registry.evaluate(case, 'python')
    receipt = _read(
        study.CASE / 'rectangular_throats_dfnd_v1.json.gz',
        '0843efeae0ab604b094e8dcd1c39b6fd7b4f063c9847695bbdecc352f5512006',
    )
    assert receipt['reference_sha256'] == registry.REFERENCE
    assert receipt['backends'] == ['python', 'rust']
    saved = receipt['cases'][case]
    # Mesh-local keys belong to the archived run. Compare physical
    # quantities and assignments when replaying in another checkout.
    assert [r['types'] for r in result['sweep']] == [r['types'] for r in saved['sweep']]
    for measured, prior in zip(
        result['volumes_nm3'], saved['volumes_nm3'], strict=True
    ):
        registry.checked_bounds(measured, prior, 9)
    for measured, prior in zip(result['throats'], saved['throats'], strict=True):
        assert measured['x_nm'] == prior['x_nm']
        assert measured['atoms'] == prior['atoms']
        registry.checked_bounds(measured['area_nm2'], prior['area_nm2'], 12)
    assert result['axis_status'] == ('ambiguous' if case == 'tied' else 'located')
    assert result['limiting_x_nm'] == (
        ['-1/16', '1/16'] if case == 'tied' else ['1/16']
    )
    assert len(result['throats']) == (1 if case == 'single' else 2)
    assert len(result['sweep']) == (7 if case == 'unequal' else 6)
    assert result['sweep'][0]['types'] == ['channel']
    assert result['sweep'][2]['types'] == (
        ['pocket', 'void', 'pocket'] if case == 'tied' else ['pocket', 'pocket']
    )
    assert result['sweep'][-2]['types'] == ['void'] * (3 if case == 'unequal' else 2)
    assert result['sweep'][-1]['types'] == ['void', 'void']
    if case == 'single':
        left, right = result['children']
        assert left['feature_id'] != right['feature_id']
        assert left['parent_id'] == right['parent_id'] == result['channel_id']
        assert left['mouth_id'] != right['mouth_id']
        assert left['portal_id'] == right['portal_id']
        assert left['support_key'] != right['support_key']
        assert set(left['contactable_atom_indices']) & set(
            right['contactable_atom_indices']
        ) == set(range(4, 8))
        assert set(left['wall_atom_indices']) == set(range(8))
        assert set(right['wall_atom_indices']) == set(range(4, 12))
        assert F(result['volumes_nm3'][0][0]) > F(result['volumes_nm3'][-1][1])
    else:
        assert result['children'] == []
        assert result['reason'] == 'requires_one_axial_throat'
        assert F(result['center_nm3'][0]) > 0
        assert result['sweep'][-2]['midpoint_fit'] == 'overlap'
        assert result['sweep'][-2]['middle_fit'] == (
            'free' if case == 'unequal' else 'overlap'
        )
        assert result['core_joins'] == (
            [[0], [0, 1], [1]] if case == 'tied' else [[0], [0], [1]]
        )


def test_registration_rejects_a_volume_from_the_other_side():
    first, second = registry.references()['single']['parts']
    with pytest.raises(ArithmeticError, match='bounds'):
        registry.checked_bounds(first['volume_nm3'], second['volume_nm3'], 9)


def test_probe_fits_the_unequal_middle_room_after_it_loses_the_midpoint():
    model = replace(study.model('unequal'), probe=42 * study.UNIT)
    # Between the two internal rings, x must exceed -16+sqrt(161)
    # and be less than 16-sqrt(324) in the protocol's units.
    assert 12**2 < (39 + 42) ** 2 - 80**2 < 13**2
    assert (40 + 42) ** 2 - 80**2 == 18**2
    assert point_is_free(model, point((-3 * study.UNIT, 0, 0)))
    assert not point_is_free(model, point((0, 0, 0)))


@pytest.mark.parametrize('case', ['single', 'unequal'])
def test_benchlab_reads_the_registered_pair_or_the_measured_middle(case):
    guide = study.CASE / 'rectangular_throats.md'
    source = (
        guide.read_text().split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    )
    topo, _, (channel,), _ = _capture(study.model(case), 'python')
    namespace = {'topo': topo, 'feature_id': channel.feature_id}
    exec(compile(source, str(guide), 'exec'), namespace)
    if case == 'single':
        assert len(namespace['children']) == 2
        assert len(topo.get_part_of_relations(channel.feature_id)) == 2
    else:
        assert namespace['middle']['extent_status'] == 'single_extent'
        assert topo.get_part_of_relations(channel.feature_id) == ()
