"""Replay the complete fixed shell supports, their volumes and the enclosure proof."""

import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import wet_shell_baseline as shells
from devtools.benchlab.probe_access_volumes import _check_model, native_result
from devtools.benchlab.shell_access_volumes import (
    ROOT,
    STUDY,
    _reference_volume,
    read_model_and_cover,
    sealed_interval,
    shell_path,
)
from devtools.benchlab.wet_feature_baseline import _incidence, _read_molecular
from devtools.reference_validator.model import Model
from devtools.reference_validator.verify._interval import _Interval
from tests.test_center_volume_balance import _balanced, _check, _volume
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result


def _profile(case, index):
    path = (
        ROOT
        / 'devguide/evidence/reference_validator_edge_volume_v1/original_retry'
        / case
        / f'profile_{index}'
    )
    manifest = (
        ROOT
        / 'docs/content/benchlab/synthetic/artifacts/reference_validator_edge_v1/bundle_manifest.json'
    )
    members = json.loads(manifest.read_bytes())['members']

    def read(name, kind):
        raw = (path / f'{name}.json').read_bytes()
        assert sha256(raw).hexdigest() == members[f'{kind}/{case}/profile_{index}.json']
        return json.loads(raw)

    model = Model.from_record(read('model', 'models'))
    assert model.source_sha256 == shells.INPUT_SHA256[case]
    return model, _reference_volume(model, read('verification', 'verification'))


def _measure(model):
    topo = _topography_from_dfnd_result(None, *native_result(model, backend='python'))
    _check_model(topo.dfnd, model)
    result = topo.get_center_volume_balance()
    _check(result)
    return result


def _curve():
    raw = (STUDY / 'curve.json').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '51cf02151f55f1a6da60a8d8d513a71feb3c1083d97ae2553874b0aa9722fc72'
    )
    return json.loads(raw)['levels']


@pytest.mark.parametrize('index,exits', [(0, 13), (1, 0), (2, 0), (3, None)])
def test_closed_shell(index, exits):
    model, reference = _profile('closed_shell', index)
    result = _measure(model)
    assert [len(r['opening_ids']) for r in result['components'].values()] == (
        [] if exits is None else [exits]
    )
    _balanced(reference - _volume(result['ocean']) - _volume(result['enclosed']))
    _balanced(reference - _volume(result['fit']))


@pytest.mark.parametrize('index', range(7))
def test_opened_shell_curve(index):
    saved = _curve()[index]
    base, _, _ = read_model_and_cover()
    model = replace(base, probe=F(saved['probe_nm']))
    assert model.digest == saved['model_sha256']
    result = _measure(model)
    assert result['result_key'] == saved['result_key']
    assert [len(r['opening_ids']) for r in result['components'].values()] == (
        [1] if index < 3 else [0] if index < 6 else []
    )

    def section(name, key):
        return _Interval(*map(F, saved['sections'][name][key]))

    for field, key in [
        ('fit', 'fit'),
        ('ocean', 'any_mouth'),
        ('enclosed', 'enclosed'),
    ]:
        actual = _volume(result[field])
        _balanced(actual - section('whole', key))
        _balanced(actual - section('toward_cap', key) - section('opposite_cap', key))
    if index in (0, 4, 6):
        fixture, reference = _profile('shell_with_opening', {0: 0, 4: 1, 6: 2}[index])
        assert model.digest == fixture.digest
        _balanced(reference - _volume(result['ocean']) - _volume(result['enclosed']))
        _balanced(reference - _volume(result['fit']))


def test_interval_has_independent_cover_and_volume_witnesses():
    model, cover, receipt = read_model_and_cover()
    rows = _curve()
    path = shell_path(replace(model, probe=F(rows[2]['probe_nm'])), cover)
    assert path['face_source_ids'] == [0, 1, 2]
    proof = sealed_interval(model, cover, F(101, 500), F(299, 1000), receipt)
    assert (proof['facets'], proof['leaves']) == (128, 218)
    assert F(proof['enclosed_lower_nm3']) > F('0.00982')
    for key in ('fit', 'any_mouth'):
        for a, b in zip(rows, rows[1:]):
            assert F(a['sections']['whole'][key][0]) >= F(
                b['sections']['whole'][key][1]
            )


@pytest.mark.parametrize(
    'case,cutoff',
    [('closed_shell', 0), ('shell_with_opening', 22), ('shell_with_opening', 23)],
)
def test_molecular_filter_and_distinct_radii(case, cutoff):
    original, reference = _profile(case, 2 if case == 'closed_shell' else 0)
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        system, ids, checked = shells.prepare(case)
        topo, _, _ = _read_molecular(
            system, ids, 1.4, 'python', checked.model, min_size=cutoff
        )
        _incidence(topo.dfnd.dfn.region_graph, checked)
        view = topo.get_center_volume_balance()
    _check(view)
    (row,) = view['components'].values()
    assert row['access'] == ('enclosed' if case == 'closed_shell' else 'ocean')
    assert view['min_size'] == cutoff
    assert row['reporting'] == ('below_min_size' if cutoff == 23 else 'registered')
    assert row['feature_id'] == (
        None if cutoff == 23 else 'VOI-1' if case == 'closed_shell' else 'POC-1'
    )
    # On the very same hull, the additional excluded volume cannot exceed
    # the change in the sum of all expanded balls, including overlaps.
    bound = F(0)
    for a, b in zip(original.atoms, checked.model.atoms, strict=True):
        assert a.center == b.center
        assert a.radius + original.probe < b.radius + checked.model.probe
        bound += F(88, 21) * (
            (b.radius + checked.model.probe) ** 3 - (a.radius + original.probe) ** 3
        )
    residual = reference - _volume(view['fit'])
    assert residual.lower <= bound and residual.upper >= 0
    assert residual.upper - residual.lower + bound <= F(1, 10**12)
