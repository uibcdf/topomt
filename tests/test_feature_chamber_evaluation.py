"""Check physical chamber alternatives against independently verified extents."""

import gzip
import json
from fractions import Fraction as F
from pathlib import Path

import pytest

from devtools.benchlab import nonaxial_chamber_admission as study
from devtools.benchlab import paired_apertures as paired
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.benchlab.shape_study import locate
from devtools.benchlab.tube_core_fields import fixture as tube
from tests.test_nonaxial_chamber_admission import RECEIPTS
from topomt import Topography
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _controls(case):
    model, paths, necks, _ = study._inputs(case)
    core, bend = paths['turned'][:2]
    fixed = [necks[n] for n in ('west', 'north', 'south')]
    windows = {}
    for index, fraction in enumerate(study.FRACTIONS, 1):
        east = [a + fraction * (b - a) for a, b in zip(core, bend, strict=True)]
        windows[f'cut-{index}'] = [
            (puw.quantity(list(p), 'nm'), tuple((x > 0) - (x < 0) for x in p))
            for p in (*fixed, east)
        ]
    return model, puw.quantity(list(core), 'nm'), windows


def _bounds(interval):
    return tuple(F(puw.get_value(v, to_unit='nm**3')) for v in interval)


def _assert_overlap(actual, expected):
    low, high = _bounds(actual)
    ref_low, ref_high = map(F, expected)
    assert max(low, ref_low) <= min(high, ref_high)
    assert high - low <= F(1, 10**9)


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', RECEIPTS)
def test_chamber_returns_common_possible_and_disputed_support(case, backend):
    model, center, choices = _controls(case)
    saved = _read(study.elbow.CASE / f'nonaxial_{case}_v1.json.gz', RECEIPTS[case])
    topo, raw, (channel,), _ = _capture(model, backend)
    before = _state(topo, raw), topo.to_records()
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        result = topo.evaluate_feature_chamber(
            channel.feature_id, center, choices, include_volumes=True
        )
    assert result['method'] == 'chamber_section_evaluation'
    assert (
        result['status'] == 'supported'
        and result['extent_status'] == 'multiple_extents'
    )
    assert result['result_key'] == saved['capture']['state']['result_key']
    assert result['source_id'] == topo.input_context.source_id
    assert len(result['extents']) == 3
    extents = {name: e for e in result['extents'] for name in e['alternatives']}
    for (name, accepted), checked in zip(
        result['alternatives'].items(), saved['candidates'], strict=True
    ):
        assert accepted['status'] == 'admitted'
        assert set(accepted['arms']) == set(saved['capture']['mouths'].values())
        assert set(accepted['separating_portals']) == set(accepted['arms'])
        _assert_overlap(
            extents[name]['volume_interval'], checked['reference_volume_nm3']
        )
    for field, reference in dict(
        common='common', possible='possible', disputed='variable'
    ).items():
        _assert_overlap(
            result['volume_intervals'][field],
            saved['envelope'][f'{reference}_volume_nm3'],
        )
    memberships = [set(e['part_ids']) for e in result['extents']]
    assert set(result['common_part_ids']) == set.intersection(*memberships)
    assert set(result['possible_part_ids']) == set.union(*memberships)
    assert set(result['disputed_part_ids']) == set(result['possible_part_ids']) - set(
        result['common_part_ids']
    )
    assert _bounds(result['volume_intervals']['disputed'])[0] > 0
    assert (_state(topo, raw), topo.to_records()) == before


def test_chamber_reports_rejected_windows_and_reuses_identical_extent():
    ackredit = pytest.importorskip('ackredit')
    model, center, choices = _controls('stepped_outlet')
    topo, _, (channel,), _ = _capture(model, 'python')
    chosen = choices['cut-2']
    outside = (puw.quantity([50, 0, 0], 'nm'), (1, 0, 0))
    topo.rename_feature(channel.feature_id, 'bent-arm')
    with ackredit.session('chamber-evaluation'):
        result = topo.evaluate_feature_chamber(
            'bent-arm',
            center,
            {
                'first': chosen,
                'same': [(p, tuple(-x for x in n)) for p, n in reversed(chosen)],
                'omitted': chosen[:-1],
                'outside': [outside, *chosen[1:]],
            },
        )
    assert result['feature_id'] == 'bent-arm'
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['status'] == 'recorded'
    assert result['extent_status'] == 'single_extent'
    assert result['extents'][0]['alternatives'] == ['first', 'same']
    assert result['alternatives']['omitted']['status'] == 'unresolved'
    assert result['alternatives']['outside']['unavailable_sections'] == [0]
    assert result['volume_intervals'] is None
    with pytest.raises(ArgumentError, match='window_alternatives'):
        topo.evaluate_feature_chamber('bent-arm', center, {'empty': []})


def test_chamber_query_rejects_missing_capture_and_on_cut_center():
    model, center, choices = _controls('near_elbow')
    empty = Topography()
    fid = empty.add_new_feature('channel')
    no_data = empty.evaluate_feature_chamber(fid, center, choices)
    assert no_data['status'] == 'unavailable'
    assert no_data['scientific_attribution'] is None

    topo, _, (channel,), _ = _capture(model, 'python')
    chosen = choices['cut-1']
    result = topo.evaluate_feature_chamber(
        channel.feature_id, chosen[-1][0], {'on': chosen}
    )
    assert result['status'] == 'unresolved' and result['extents'] == []
    assert result['alternatives']['on']['reason'] == 'center_on_selected_patch'


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_two_original_openings_support_a_measured_center_between_two_windows(backend):
    model = tube(0.215, 'original')
    topo, _, (channel,), _ = _capture(model, backend)
    center = puw.quantity([0, 0, 0], 'nm')
    windows = {
        'bounded': [
            (puw.quantity([x, 0, 0], 'nm'), (1, 0, 0)) for x in (-F(1, 16), F(1, 16))
        ]
    }
    report = topo.evaluate_feature_chamber(channel.feature_id, center, windows)
    assert report['extent_status'] == 'single_extent'
    assert len(report['alternatives']['bounded']['arms']) == 2
    assert report['volume_intervals'] is None

    other, _, _, _ = _capture(model, backend)
    topo.dfnd = other.dfnd
    replaced = topo.evaluate_feature_chamber(channel.feature_id, center, windows)
    assert replaced['reason'] == 'requires_matching_capture'
    assert replaced['extents'] == []


def test_saved_channel_preserves_checked_chamber_alternatives(tmp_path, monkeypatch):
    models, paths = paired.geometry()
    topo, raw, parents, _ = _capture(models['repeated'], 'python')
    core = paths['turned'][0]
    region = locate(topo.dfnd, core)['region_ids'][0]
    (channel,) = [feature for feature in parents if region in feature.region_ids]
    feature_id = channel.feature_id
    center = puw.quantity(list(core), 'nm')
    fixed = [(-F(1, 4), 0, 0), (0, F(1, 4), 0), (0, -F(1, 4), 0)]
    windows = {
        name: [
            (puw.quantity(list(p), 'nm'), tuple((x > 0) - (x < 0) for x in p))
            for p in (*fixed, (x, 0, 0))
        ]
        for name, x in (('near', paired.NEAR), ('remote', paired.REMOTE))
    }
    original = topo.evaluate_feature_chamber(
        feature_id, center, windows, include_volumes=True
    )
    guide = (
        Path(__file__).resolve().parents[1] / 'docs/content/user/reading_topography.md'
    )
    section = guide.read_text().split(
        '### Save the chamber evaluation with its capture', 1
    )[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    namespace = dict(
        topo=topo,
        feature_id=feature_id,
        center=center,
        windows=windows,
        chamber_evaluation=original,
        puw=puw,
    )
    monkeypatch.chdir(tmp_path)
    exec(compile(block, str(guide), 'exec'), namespace)
    restored = namespace['restored']
    saved = namespace['saved_evaluation']
    assert namespace['channel_id'] == feature_id
    assert restored.get_feature_spatial_support(
        feature_id
    ) == topo.get_feature_spatial_support(feature_id)
    assert restored.to_records() == topo.to_records()
    assert _state(restored, raw) == _state(topo, raw)
    assert [
        (bank.component_id, bank.node_indices, bank.boundary_face_ids)
        for bank in restored.dfnd.dfn.components.dry
    ] == [
        (bank.component_id, bank.node_indices, bank.boundary_face_ids)
        for bank in topo.dfnd.dfn.components.dry
    ]
    assert saved['extent_status'] == 'multiple_extents'
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        result = restored.evaluate_feature_chamber(
            namespace['channel_id'],
            namespace['saved_center'],
            namespace['saved_windows'],
            include_volumes=True,
        )
    for key in (
        'feature_id',
        'component_key',
        'source_id',
        'mesh_key',
        'result_key',
        'openings',
        'alternatives',
        'extent_status',
        'common_part_ids',
        'common_extent_groups',
        'possible_part_ids',
        'disputed_part_ids',
    ):
        assert result[key] == saved[key] == original[key]

    receipt = paired.CASE / 'paired_apertures_repeated_v1.json.gz'
    checked = json.loads(gzip.decompress(receipt.read_bytes()))
    assert [e['alternatives'] for e in result['extents']] == [
        e['alternatives'] for e in saved['extents']
    ]
    for field, reference in (
        ('common', 'common'),
        ('possible', 'possible'),
        ('disputed', 'variable'),
    ):
        expected = checked['envelope'][f'{reference}_volume_nm3']
        lo, hi = map(F, namespace['saved_bounds_nm3'][field])
        ref_lo, ref_hi = map(F, expected)
        assert max(lo, ref_lo) <= min(hi, ref_hi) and hi - lo <= F(1, 10**9)
        _assert_overlap(result['volume_intervals'][field], expected)
