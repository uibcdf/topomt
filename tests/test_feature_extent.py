from fractions import Fraction

import pytest


@pytest.mark.parametrize(
    'unit,measure',
    [
        ('nm**3', 'volume'),
        ('angstrom**2', 'area'),
        ('pm', 'length'),
        ('count', 'count'),
    ],
)
def test_same_overlap_on_different_geometric_supports(unit, measure):
    from topomt.tools.features import FeatureExtentReference

    source = {'left': (2, 0), 'gate': (1, 3), 'far': (2, 1)}
    ref = FeatureExtentReference(
        source, unit=unit, support_key='frame0/support', reference_key='distal'
    )
    source['left'] = (0, 0)
    result = ref.compare(['left', 'gate', 'gate'], support_key='frame0/support')
    assert result['unit'] == unit and result['measure'] == measure
    assert result['selected_ids'] == ('left', 'gate')
    assert (
        result['support_key'] == 'frame0/support'
        and result['reference_key'] == 'distal'
    )
    assert result['captured'] == (3, 3) and result['missed'] == (2, 2)
    assert result['excess'] == (3, 3) and result['symmetric_difference'] == (5, 5)
    assert result['coverage'] == (Fraction(3, 5),) * 2
    assert result['purity'] == (Fraction(1, 2),) * 2
    assert result['minimum_union_error'] == (2, 2)
    assert ref.compare([], support_key='frame0/support')['purity'] is None
    with pytest.raises(ValueError, match='support'):
        ref.compare(['left'], support_key='frame1/support')
    with pytest.raises(ValueError, match='Unknown'):
        ref.compare(['missing'], support_key='frame0/support')


def test_exact_interval_and_an_empty_reference_keep_denominators_explicit():
    from topomt.tools.features import FeatureExtentReference

    ref = FeatureExtentReference(
        {1: (('1/3', '2/3'), (1, 2)), 2: (0, 3)},
        unit='nm',
        support_key='track',
        reference_key='arc',
    )
    result = ref.compare([1], support_key='track')
    assert result['purity'] == (Fraction(1, 7), Fraction(2, 5))
    assert result['coverage'] == (1, 1)
    assert result['minimum_union_error'] == (Fraction(1, 3), Fraction(2, 3))
    empty = FeatureExtentReference(
        {1: (0, 1)}, unit='nm', support_key='track', reference_key='empty'
    )
    result = empty.compare([1], support_key='track')
    assert result['coverage'] is None and result['purity'] == (0, 0)


@pytest.mark.parametrize(
    'parts,unit',
    [
        ({1: (-1, 0)}, 'nm'),
        ({1: ((2, 1), 0)}, 'nm'),
        ({1: (float('nan'), 0)}, 'nm'),
        ({1: (True, 0)}, 'nm'),
        ({1: (0, 1)}, 'ps'),
        ({1: (1, 2)}, 'radian'),
        ({1: (0.5, 1)}, 'count'),
        ({True: (1, 0)}, 'nm'),
        ({1: (1,)}, 'nm'),
    ],
)
def test_invalid_partition_or_units_are_rejected(parts, unit):
    from topomt.tools.features import FeatureExtentReference

    with pytest.raises(ValueError):
        FeatureExtentReference(parts, unit=unit, support_key='one', reference_key='cut')


def test_registered_mouth_uses_its_aperture_patches_and_credits_only_a_completed_comparison():
    from topomt import Topography
    from topomt.features import Mouth
    from topomt.tools.features import FeatureExtentReference

    ackredit = pytest.importorskip('ackredit')
    topo = Topography()
    mouth = Mouth(feature_id='M-1', patch_ids=[10])
    topo.add_feature(mouth)
    with ackredit.session('measured aperture'):
        ref = FeatureExtentReference(
            {10: (2, 0), 11: (1, 1)},
            unit='nm**2',
            support_key='frame0/patches',
            reference_key='opening',
        )
        with pytest.raises(ValueError):
            ref.compare(topo['M-1'].patch_ids, support_key='frame1/patches')
        assert not ackredit.get_attribution().to_dict()['uses']
        result = ref.compare(topo['M-1'].patch_ids, support_key='frame0/patches')
        assert result['coverage'] == (Fraction(2, 3),) * 2 and result['purity'] == (
            1,
            1,
        )
        assert result['scientific_attribution']['status'] == 'recorded'
        assert ackredit.get_attribution().to_dict()['uses']


def test_explicit_area_unit_survives_a_different_application_length_policy():
    import subprocess
    import sys

    code = """
import pyunitwizard as puw
puw.configure.set_standard_units(['angstroms'], provenance='extent-test')
from topomt.tools.features import FeatureExtentReference
ref = FeatureExtentReference({1:(1,0)}, unit='nm**2', support_key='patches', reference_key='cut')
score = ref.compare([1], support_key='patches')
assert score['unit'] == 'nm**2' and score['captured'] == (1, 1)
"""
    subprocess.run([sys.executable, '-c', code], check=True)
