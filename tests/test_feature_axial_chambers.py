"""Check measured chamber motifs and their original mouth and portal evidence."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import tube_core_fields as study
from devtools.benchlab.aperture import Sections
from devtools.benchlab.four_window_chamber_reference import _measure
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.volume_request import VolumeRequest
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _quantity_bounds(interval, unit):
    return tuple(F(float(puw.get_value(v, to_unit=unit))) for v in interval)


def _overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


@pytest.fixture(scope='module', params=study.CASES)
def reference(request):
    case = request.param
    model = study.fixture(0.215, case)
    (portal,) = Sections(model).cut(point((0, 0, 0)), point((1, 0, 0))).parts
    lo, hi = model.domain.lower, model.domain.upper
    peaks = study.analytic_reference()['peaks_nm']
    rooms = []
    for name, end, box in (
        ('left', lo[0], Box(lo, point((0, *hi[1:])))),
        ('right', hi[0], Box(point((0, *lo[1:])), hi)),
    ):
        proof = _measure(
            replace(model, domain=box),
            {
                'core': point(tuple(map(F, peaks[name]))),
                'terminal': point((end, 0, 0)),
                'portal': point((0, 0, 0)),
            },
            VolumeRequest(absolute_nm3=F(1, 10**9)),
        )
        assert proof['regions'] == 1 and proof['openings'] == 2
        locations = proof['locations']
        assert len({row['region'] for row in locations.values()}) == 1
        assert locations['terminal']['opening'] != locations['portal']['opening']
        rooms.append(tuple(map(F, proof['volume_nm3'])))
    return case, model, rooms, (portal.area.lower, portal.area.upper)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_axial_capacity_returns_two_spatial_chamber_motifs(reference, backend):
    case, model, rooms_ref, area_ref = reference
    topo, raw, (parent,), _ = _capture(model, backend)
    before = _state(topo, raw), topo.to_records()
    report = topo.get_feature_axial_capacity(
        parent.feature_id, include_chambers=True, backend=backend
    )
    assert report['status'] == 'resolved'
    readback = report['chambers']
    assert readback['status'] == 'resolved'
    assert readback['section']['position_nm'] == ['0', '0', '0']
    portal = readback['portal']
    assert _overlap(_quantity_bounds(portal['area_interval'], 'nm**2'), area_ref)
    a, b = readback['motifs']
    assert portal['part_ids'] == [a['part_id'], b['part_id']]
    assert [r['kind'] for r in (a, b)] == ['chamber', 'chamber']
    assert [r['core_id'] for r in (a, b)] == [0, 1]
    assert [r['opening_id'] for r in (a, b)] == report['opening_ids']
    assert {r['mouth_id'] for r in (a, b)} == {
        m.feature_id for m in topo.children_of(parent.feature_id)
    }
    source = {atom.source_id: atom.center for atom in model.atoms}
    for native, end in zip(
        (a, b), (model.domain.lower[0], model.domain.upper[0]), strict=True
    ):
        mouth = topo.get_feature_by_id(native['mouth_id'])
        assert {source[i][0] for i in mouth.atom_indices} == {end}
    for native, expected in zip((a, b), rooms_ref, strict=True):
        volume = _quantity_bounds(native['volume_interval'], 'nm**3')
        assert volume[0] > 0 and _overlap(volume, expected)
        pieces = [_quantity_bounds(v, 'nm**3') for v in native['regions'].values()]
        assert _overlap(tuple(map(sum, zip(*pieces, strict=True))), volume)
    overlap = set(a['regions']) & set(b['regions'])
    assert readback['shared_region_ids'] == sorted(overlap)
    if case == 'original':
        assert not overlap
    else:
        assert overlap
        assert all(
            _quantity_bounds(room['regions'][i], 'nm**3')[0] > 0
            for room in (a, b)
            for i in overlap
        )
    whole = topo.get_feature_center_volume(parent.feature_id)
    assert set(a['regions']) | set(b['regions']) == set(whole['regions'])
    for i, row in whole['regions'].items():
        fractions = [
            _quantity_bounds(room['regions'][i], 'nm**3')
            for room in (a, b)
            if i in room['regions']
        ]
        assert _overlap(
            tuple(map(sum, zip(*fractions, strict=True))),
            _quantity_bounds(row['interval'], 'nm**3'),
        )
    assert (_state(topo, raw), topo.to_records()) == before


def test_chamber_readback_is_opt_in_and_reports_unavailable_axial_geometry():
    model = study.fixture(0.215, 'original')
    topo, _, (parent,), _ = _capture(model, 'python')
    with pytest.raises(ArgumentError, match='include_chambers'):
        topo.get_feature_axial_capacity(parent.feature_id, include_chambers='yes')
    assert 'chambers' not in topo.get_feature_axial_capacity(parent.feature_id)
    atom = model.atoms[0]
    uneven = replace(
        model, atoms=(replace(atom, radius=atom.radius + F(1, 1024)), *model.atoms[1:])
    )
    topo, _, (parent,), _ = _capture(uneven, 'python')
    result = topo.get_feature_axial_capacity(parent.feature_id, include_chambers=True)
    assert result['status'] == 'unavailable'
    assert result['chambers']['status'] == 'unavailable'
    assert result['chambers']['reason'] == 'requires_resolved_axial_capacity'
    assert result['chambers']['motifs'] == []


def test_chambers_follow_geometry_under_source_reordering_and_feature_renaming():
    model = study.fixture(0.215, 'original')
    topo, _, (parent,), _ = _capture(model, 'python')
    before = topo.get_feature_axial_capacity(parent.feature_id, include_chambers=True)
    model = replace(model, atoms=tuple(reversed(model.atoms)))
    reordered, _, (parent,), _ = _capture(model, 'python')
    first = reordered.get_feature_axial_capacity(
        parent.feature_id, include_chambers=True
    )
    left, right = first['chambers']['motifs']
    initial_mouth_ids = [left['mouth_id'], right['mouth_id']]
    reordered.rename_feature(parent.feature_id, 'tube')
    reordered.rename_feature(left['mouth_id'], 'left-exit')
    reordered.rename_feature(right['mouth_id'], 'right-exit')
    after = reordered.get_feature_axial_capacity('tube', include_chambers=True)
    assert after['feature_id'] == 'tube'
    assert after['chambers']['status'] == 'resolved'
    assert [r['mouth_id'] for r in after['chambers']['motifs']] == [
        'left-exit',
        'right-exit',
    ]
    assert [r['mouth_id'] for r in first['chambers']['motifs']] == initial_mouth_ids
    assert after['chambers']['section'] == before['chambers']['section']
    for original, received in zip(
        before['chambers']['motifs'], after['chambers']['motifs'], strict=True
    ):
        assert original['core_witness_nm'] == received['core_witness_nm']
        assert _overlap(
            _quantity_bounds(original['volume_interval'], 'nm**3'),
            _quantity_bounds(received['volume_interval'], 'nm**3'),
        )
