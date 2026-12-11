import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256

from devtools.benchlab.chamber_boundary_sections import section_fits
from devtools.benchlab.multiarm_chamber import CASE, _plane, _signature, reserve
from devtools.reference_validator.model import Box, point
from devtools.reference_validator.verify.geometry import segment_is_free


def test_witness_partition_is_independent_of_component_ids():
    a = {'center': {'free': True, 'region': 1}, 'east': {'free': True, 'region': 1}}
    b = {
        'center': {'free': True, 'region': 'R3'},
        'east': {'free': True, 'region': 'R3'},
    }
    assert _signature(a) == _signature(b)
    b['east']['region'] = 'R4'
    assert _signature(a) != _signature(b)


def test_two_arm_constraints_cannot_hold_at_a_common_radius():
    model = replace(reserve(tighter_north=True), probe=Fraction(135, 1024))
    assert isinstance(model.domain, Box)
    assert segment_is_free(model, point((0, 0, 0)), point((Fraction(3, 8), 0, 0)))
    north = _plane(model.domain, 1, Fraction(1, 4))
    assert {p[0] for p in north} == {Fraction(-3, 4), Fraction(1)}
    assert not section_fits(model, north)


def test_original_inner_plane_is_uncut_at_the_intermediate_probe():
    model = replace(reserve(), probe=Fraction(135, 1024))
    assert isinstance(model.domain, Box)
    assert section_fits(model, _plane(model.domain, 1, Fraction(1, 4)))


def test_archived_matched_chambers_change_boundary_without_a_connectivity_disagreement():
    cases = []
    for prefix in ('', 'tight_'):
        pred = (CASE / f'{prefix}predictions_v1.json.gz').read_bytes()
        with gzip.open(CASE / f'{prefix}reference_v1.json.gz', 'rt') as archive:
            reference = json.load(archive)
        assert reference['predictions_sha256'] == sha256(pred).hexdigest()
        assert reference['open_chamber']['regions'] == 1
        assert reference['open_chamber']['openings'] == 4
        assert len(reference['cuts']) == 4
        assert all(cut['native_agrees'] for cut in reference['cuts'].values())
        assert reference['cuts']['mouth_loss']['center_openings'] == 0
        assert reference['radius_bound']['east_path_free']
        cases.append(reference)

    wider, tighter = cases
    assert all(wider['cuts']['late']['window_matches'].values())
    assert not wider['radius_bound']['north_inner_covered']
    assert tighter['radius_bound']['north_inner_covered']
    assert not tighter['cuts']['late']['window_matches']['north']
    assert tighter['cuts']['late']['window_matches']['east']
    assert len(tighter['controls']) == 6
    east, north = (tighter['spans'][arm] for arm in ('east', 'north'))
    assert east['hull_anchor']['region'] == east['center']['region']
    assert north['hull_anchor']['region'] != north['center']['region']
    for span in (east, north):
        assert span['hull_anchor']['free']
        lo, hi = map(Fraction, span['anchor_component_volume_nm3'])
        assert 0 < lo <= hi
