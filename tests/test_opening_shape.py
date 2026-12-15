"""Retain source identity and public ownership in the spatial survey."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from math import inf, nextafter

import pytest

from devtools.benchlab import opening_shape as study
from devtools.benchlab.local_exit_reference import ROOT, model_for
from devtools.benchlab.local_moments import _load
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_study import agree as agree_shape
from devtools.benchlab.shell_access_volumes import _reference_volume
from devtools.reference_validator.verify._interval import _Interval
from topomt.dfnd import available_dfnd_backends

ARCHIVES = {
    (
        study.WELL,
        1.4,
    ): '9dd4ab5c6398b8c5b51aef28f244267e6f45a36c1d5925abe5f8e5500ee5e6ea',
    (
        study.WELL,
        2.2,
    ): 'c7d8e6ad1262a361f4405e0f0c7f8af36b4b077a87df08f83a465f13427693bc',
    (
        study.GROOVE,
        1.4,
    ): '067d6001138dfb04a79442ca95924976b798a77515b2212dad24203cffa2236b',
    (
        study.GROOVE,
        2.2,
    ): '8560b08730f553d7786bd571afe95b3e0fc3ba5e23b86e7bdef03895516efc5e',
    (
        study.TUBE,
        1.4,
    ): 'e6180cc4a2ee171615475d9100300c2299d04290e73a89ebb85209c77553428e',
    (
        study.TUBE,
        1.2,
    ): '721f214da6e8954612d3e70beb532d9c6882881a402d95d596b0489457a9351e',
}


def _interval(pair):
    return _Interval(*map(F, pair))


@pytest.mark.parametrize(
    'radius,digest',
    [
        (1.2, '2690e8783a1e2db9ba1abb7060295e3fc3114960ec7aebf19f0ba1cb20a24f3c'),
        (1.4, '764eee5461090f9b09d2a2a0277b7fe207143ef423f841f19a819fc963b109e0'),
    ],
)
def test_volume_loss_is_bounded_by_the_one_step_radius_change(radius, digest):
    reference = model_for(study.TUBE, radius)
    directory = (
        ROOT
        / 'devguide/evidence/reference_validator_edge_volume_v1/original_retry'
        / study.TUBE
    )
    raw = (
        directory / f'profile_{int(radius == 1.4)}' / 'verification.json'
    ).read_bytes()
    assert sha256(raw).hexdigest() == digest
    verified = _reference_volume(reference, json.loads(raw))
    recorded = json.loads(
        gzip.decompress(study.archive(study.TUBE, radius).read_bytes())
    )
    (parent,) = recorded['parents'].values()
    loss = verified - _interval(parent['moments'][0])
    # Adding complete shells overestimates the lost volume. The rational
    # factor uses pi < 22/7 and includes overlaps and exterior portions.
    bound = F(88, 21) * sum(
        (F(nextafter(float(a.radius), inf)) + reference.probe) ** 3
        - (a.radius + reference.probe) ** 3
        for a in reference.atoms
    )
    assert 0 <= loss.lower <= loss.upper <= bound


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case,radius', study.CUTS)
def test_replay_measurement_inputs_and_check_partition(case, radius, backend):
    path = study.archive(case, radius)
    blob = path.read_bytes()
    assert sha256(blob).hexdigest() == ARCHIVES[case, radius]
    saved = json.loads(gzip.decompress(blob))
    assert {'geometry', 'dfnd', 'component_analysis'} <= {
        r['context']['method'] for r in saved['scientific_attribution']['references']
    }
    model, topo, keys = study.receive(case, radius, backend)
    assert keys == saved['source']
    assert saved['protocol'] == study.PROTOCOL
    assert saved['parents'].keys() == keys['features'].keys()
    for key, row in saved['parents'].items():
        raw = _load(row['moments'])
        observed = study.observation(
            model,
            getattr(topo, 'dfnd'),
            raw,
            component=keys['features'][key]['component'],
        )
        agree_shape([row['shape'], observed['shape']])
        assert row['location'] == observed['location']
        assert agree(
            _interval(row['open_share']),
            _interval(row['hull']) / (_interval(row['hull']) + _interval(row['wall'])),
        )
        assert agree(
            _interval(row['shape']['ratio']), _interval(observed['shape']['ratio'])
        )
        if case == study.WELL and radius == 2.2 and key == 'POC-1':
            (atom,) = [a for a in model.atoms if a.source_id == 89]
            center = row['shape']['center_nm']
            d2 = sum(
                max((F(v) - c) ** 2 for v in pair)
                for c, pair in zip(atom.center, center, strict=True)
            )
            assert d2 < (atom.radius + model.probe) ** 2
            assert row['location']['status'] == 'blocked'
        assert row['mouths'].keys() == keys['features'][key]['mouths'].keys()
        assert agree(
            _interval(row['wall']), _sum(map(_interval, row['atoms'].values()))
        )
        assert set(map(int, row['atoms'])) <= {a.source_id for a in model.atoms}
        assert agree(
            _interval(row['hull']),
            _sum(_interval(m['total']) for m in row['mouths'].values()),
        )
        for name, mouth in row['mouths'].items():
            assert sorted(map(int, mouth['patches'])) == sorted(
                keys['features'][key]['mouths'][name]['patch_ids']
            )
            assert agree(
                _interval(mouth['total']),
                _sum(map(_interval, mouth['patches'].values())),
            )
            for areas in mouth['bands'].values():
                assert agree(
                    _interval(mouth['total']), _sum(map(_interval, areas.values()))
                )
        assert _interval(row['hull']).lower > 0 and _interval(row['wall']).lower > 0


def test_profile_predictions_at_both_grid_offsets():
    def parents(case, probe):
        blob = study.archive(case, probe).read_bytes()
        return list(json.loads(gzip.decompress(blob))['parents'].values())

    (well,) = parents(study.WELL, 1.4)
    (groove,) = parents(study.GROOVE, 1.4)
    (tube,) = parents(study.TUBE, 1.4)
    for a, b in ((well, groove), (groove, tube)):
        assert (
            _interval(a['shape']['ratio']).upper < _interval(b['shape']['ratio']).lower
        )
        assert _interval(a['open_share']).lower > _interval(b['open_share']).upper

    for suffix in ('', ' shifted'):
        for radius in (1.4, 2.2):
            (g,) = parents(study.GROOVE, radius)
            (mouth,) = g['mouths'].values()
            areas = mouth['bands']['x' + suffix]
            assert all(_interval(areas[str(i)]).lower > 0 for i in (-1, 0, 1))
            assert len(areas) > len(mouth['bands']['y' + suffix])
        for radius in (1.4, 1.2):
            (t,) = parents(study.TUBE, radius)
            left, right = t['mouths'].values()
            assert max(map(int, left['bands']['z' + suffix])) < -1
            assert min(map(int, right['bands']['z' + suffix])) > 1
    assert len(parents(study.WELL, 2.2)) == 2
