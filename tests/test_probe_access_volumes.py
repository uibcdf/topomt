"""Access gains on a fixed hull and fixed spatial sections."""

import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256

import pytest

import topomt as tpm
from devtools.benchlab import catalog_topology
from devtools.benchlab import probe_access_volumes as volumes
from devtools.benchlab import two_chamber_tube as tube
from devtools.benchlab.probe_radius_tree import probe_radius_tree
from devtools.reference_validator.model import (
    Atom,
    Box,
    Model,
    decode_point,
    decode_scalar,
    point,
)
from devtools.reference_validator.verify._interval import _exact, _pi
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


def test_separate_corner_octants_give_a_sphere_and_bisect_exactly():
    box = Box(point((0, 0, 0)), point((1, 1, 1)))
    atoms = tuple(Atom(i, point(p), Fraction(1, 8)) for i, p in enumerate(box.vertices))
    model = Model(atoms, Fraction(1, 8), box, '0' * 64)
    data = volumes.native_data(model, backend='python')
    half = Box(box.lower, point((Fraction(1, 2), 1, 1)))
    # Eight disjoint octants give the volume of one sphere of radius 1/4 nm.
    expected = _exact(1) - _pi(64) * _exact(Fraction(1, 48))
    for support, divisor in [(None, 1), (half, 2)]:
        result = volumes.measure_cut(data, model, section=support, backend='python')
        measured = result.fit
        assert measured.lower <= expected.upper / divisor
        assert measured.upper >= expected.lower / divisor
        assert measured.upper - measured.lower < Fraction(1, 2**45)
        assert result.ocean == measured and result.enclosed == _exact(0)
        assert result.geometric_nm3 == Fraction(1, divisor)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_chamber_volume_gain_and_named_entrance_do_not_count_both_mouths(backend):
    probes = [0.285, 0.220, 0.215]
    data = tube.native_data(probes[0], backend=backend)
    anchors = tube.read_input()['chamber_anchors']
    tree = probe_radius_tree(
        data,
        puw.quantity(probes, 'nm'),
        anchors={k: puw.quantity(v, 'nm') for k, v in anchors.items()},
        mouth_points={'left_end': puw.quantity([-0.5, 0, 0], 'nm')},
        backend=backend,
    )
    # A section on the right can reach a target on the left through the rest of H.
    section = Box(point((0, -0.375, -0.375)), point((0.5, 0.375, 0.375)))
    cuts = []
    for r in probes:
        result = (
            data
            if r == probes[0]
            else data.at_probe(puw.quantity(r, 'nm'), backend=backend)
        )
        cuts.append(
            volumes.measure_cut(
                result, tube.reference_model(r), section=section, backend=backend
            )
        )
    high, mid, low = cuts
    assert high.fit.lower > 0 and high.ocean == _exact(0)
    assert mid.ocean == mid.fit and low.ocean == low.fit
    assert len(mid.by_region) == 2 and len(low.by_region) == 1
    assert sorted(v.lower > 0 for v in mid.by_region.values()) == [False, True]
    for target in ({}, {'anchor': 'left'}, {'mouth_point': 'left_end'}):
        gain = volumes.access_gain(tree, mid, low, **target)
        assert gain['status'] == 'resolved'
        assert gain['newly_habitable'].lower > 0
        assert gain['newly_connected'] == (mid.fit if target else _exact(0))
    opened = volumes.access_gain(tree, high, mid)
    assert opened['newly_connected'] == high.fit
    assert volumes.access_gain(tree, high, mid, anchor='right')[
        'newly_connected'
    ] == _exact(0)
    tree['intervals'][1]['regions']['complete'] = False
    assert volumes.access_gain(tree, mid, low)['status'] == 'unresolved'


def test_model_and_section_mismatches_are_rejected():
    model = tube.reference_model(0.220)
    data = tube.native_data(0.220, backend='python')
    for changed in (
        replace(model, probe=Fraction(1, 4)),
        replace(
            model,
            atoms=(replace(model.atoms[0], radius=Fraction(1, 8)), *model.atoms[1:]),
        ),
        replace(model, domain=Box(point((-1, -1, -1)), point((1, 1, 1)))),
    ):
        with pytest.raises(ValueError, match='model|hull'):
            volumes.measure_cut(data, changed, backend='python')
    empty = Box(point((1, 1, 1)), point((2, 2, 2)))
    cut = volumes.measure_cut(data, model, section=empty, backend='python')
    assert cut.geometric_nm3 == 0 and cut.fit == _exact(0)
    assert len(cut.by_region) == 2


def test_volume_attribution_records_the_existing_dfn_and_preserves_saved_reading():
    ackredit = pytest.importorskip('ackredit')
    model = tube.reference_model(0.220)
    data = tube.native_data(0.220, backend='python')
    with ackredit.session('whole-hull volume'):
        cut = volumes.measure_cut(data, model, backend='python')
    refs = tpm.get_attribution(cut)
    assert refs['status'] == 'recorded'
    assert any(
        r['target'].endswith('measure_cut') and r['roles'] == ['reused_result']
        for r in refs['references']
    )


def test_sealed_interval_replays_all_subtriangles_and_rejects_missing_evidence():
    from devtools.benchlab.shell_access_volumes import (
        read_model_and_cover,
        sealed_interval,
    )

    model, cover, receipt = read_model_and_cover()
    start, stop = Fraction(101, 500), Fraction(299, 1000)
    proof = sealed_interval(model, cover, start, stop, receipt)
    assert proof['facets'] == 128 and proof['leaves'] == 218
    assert Fraction(proof['minimum_squared_margin_nm2']) > 0
    assert Fraction(proof['enclosed_lower_nm3']) * 1000 > Fraction('9.82')
    for altered in (
        dict(cover, cover_leaves=cover['cover_leaves'][1:]),
        dict(cover, hull_faces=cover['hull_faces'][1:]),
        dict(cover, input_sha256='1' * 64),
    ):
        with pytest.raises(ValueError):
            sealed_interval(model, altered, start, stop, receipt)
    with pytest.raises(ValueError, match='cover'):
        sealed_interval(model, cover, Fraction(14, 100), stop, receipt)
    with pytest.raises(ValueError, match='radius'):
        sealed_interval(model, cover, start, Fraction(31, 100), receipt)
    with pytest.raises(ValueError, match='volume'):
        sealed_interval(model, cover, start, stop, dict(receipt, model_sha256='0' * 64))
    with pytest.raises(ValueError, match='volume'):
        sealed_interval(
            model,
            cover,
            start,
            stop,
            dict(receipt, volume_lower=['1', '2'], volume_upper=['1', '2']),
        )


@pytest.mark.parametrize('case', ['surface_groove', 'conical_channel'])
def test_open_groove_and_enclosed_tapered_tip_have_different_gain_supports(case):
    ref = catalog_topology.read_reference(case)
    profiles = ref['profiles'][:2]
    data = catalog_topology.run(case, profiles[0]['probe_angstroms']).dfnd
    probes = puw.quantity([float(decode_scalar(p['probe_nm'])) for p in profiles], 'nm')
    if case == 'surface_groove':
        tree = probe_radius_tree(data, probes)
        larger, smaller = tree['levels']
        assert all(
            len(c['regions']) == len(c['openings']) == 1 for c in (larger, smaller)
        )
        result = volumes.gain_supports(larger, smaller, tree['intervals'][0])
        assert result['status'] == 'resolved'
        assert result['newly_connected_larger_ids'] == []
    else:
        points = profiles[0]['anchors']
        assert points['axis_14A']['point_state'] == 'free'
        assert points['axis_14A']['region_id'] != points['wide_end']['region_id']
        tree = probe_radius_tree(
            data,
            probes,
            anchors={
                'tip': puw.quantity(decode_point(points['axis_14A']['point']), 'nm')
            },
            mouth_points={
                'wide': puw.quantity(decode_point(points['wide_end']['point']), 'nm')
            },
        )
        larger, smaller = tree['levels']
        result = volumes.gain_supports(
            larger, smaller, tree['intervals'][0], mouth_point='wide'
        )
        assert result['status'] == 'resolved'
        tip = smaller['anchors']['tip']
        assert (
            tip['access'] == 'enclosed'
            and tip['component_id'] not in result['smaller_selected_ids']
        )
        assert result['smaller_selected_ids'] == [
            smaller['mouth_points']['wide']['component_id']
        ]


def test_twelve_ball_branch_volumes_match_the_independent_regional_integral():
    from devtools.reference_validator.edge_volume import edge_volume_proposal
    from devtools.reference_validator.power_cells import topology_certificate
    from devtools.reference_validator.verify import verify
    from devtools.reference_validator.volume_request import VolumeRequest

    model = tube.reference_model(0.220)
    data = tube.native_data(0.220, backend='python')
    native = volumes.measure_cut(data, model, backend='python')
    reference = verify(
        model,
        edge_volume_proposal(
            model,
            topology_certificate(model),
            VolumeRequest(relative=Fraction(1, 2**24)),
        ),
    )
    assert len(native.by_region) == len(reference['regions']) == 2
    # Reflection in x = 0 exchanges the two regions. Both independent region
    # enclosures must contain the same physical volume.
    lo = max(
        [v.lower for v in native.by_region.values()]
        + [decode_scalar(r['lower']) for r in reference['regions']]
    )
    hi = min(
        [v.upper for v in native.by_region.values()]
        + [decode_scalar(r['upper']) for r in reference['regions']]
    )
    assert 0 < lo <= hi


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_saved_shell_volumes_and_native_branch_inclusions(backend):
    from devtools.benchlab.shell_access_volumes import STUDY, read_model_and_cover
    from devtools.reference_validator.verify.geometry import volume
    from devtools.reference_validator.volume_request import VolumeRequest

    saved = json.loads((STUDY / 'measurements.json').read_bytes())
    assert (
        saved['protocol_sha256']
        == sha256((STUDY / 'protocol.json').read_bytes()).hexdigest()
    )
    assert tpm.get_attribution(saved)['status'] == 'recorded'
    model, _, _ = read_model_and_cover()
    base = volumes.native_data(model, backend=backend)
    levels = saved['levels']
    probes = puw.quantity([float(Fraction(v['probe_nm'])) for v in levels], 'nm')
    tree = probe_radius_tree(
        base, probes, anchors={'origin': puw.quantity([0, 0, 0], 'nm')}, backend=backend
    )
    tol = Fraction(1, 2**24)
    request = VolumeRequest(tol * volume(model.domain), tol)
    assert [c['origin_access'] for c in levels] == ['excluded', 'enclosed', 'open']
    for actual, row in zip(tree['levels'], levels, strict=True):
        assert [len(r['opening_ids']) for r in actual['regions']] == [
            len(o) for o in row['openings'].values()
        ]
        assert actual['anchors']['origin']['access'] == row['origin_access']
        whole = row['sections']['whole']
        lo, hi = map(Fraction, whole['fit'])
        ref_lo, ref_hi = map(Fraction, row['reference_nm3'])
        assert max(lo, ref_lo) <= min(hi, ref_hi) and request.satisfied(lo, hi)
        for key in ('fit', 'any_mouth', 'enclosed'):
            halves = [
                list(map(Fraction, row['sections'][s][key]))
                for s in ('opposite_cap', 'toward_cap')
            ]
            lower, upper = map(Fraction, whole[key])
            assert max(lower, halves[0][0] + halves[1][0]) <= min(
                upper, halves[0][1] + halves[1][1]
            )
    interval = tree['intervals'][1]
    (link,) = interval['regions']['links']
    assert link['larger_id'] == levels[1]['origin_region']
    assert link['smaller_id'] == levels[2]['origin_region']
    assert saved['branch_inclusions'][1] == [link]
    gain = saved['gains_3_to_1_4_angstrom']['whole']
    for target in gain.values():
        for k in ('newly_connected', 'newly_habitable'):
            assert request.satisfied(*map(Fraction, target[k]))
    assert gain['any_mouth']['newly_connected'] == levels[1]['sections']['whole']['fit']
    assert list(map(Fraction, gain['origin']['newly_connected'])) == [0, 0]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_shell_volume_curve_marks_access_on_both_sides_of_closure(backend):
    from devtools.benchlab.shell_access_volumes import (
        STUDY,
        read_model_and_cover,
        shell_path,
    )

    model, cover, _ = read_model_and_cover()
    start = replace(model, probe=Fraction(float(Fraction('0.200'))))
    path = shell_path(start, cover)
    assert path['face_source_ids'] == [0, 1, 2]
    with pytest.raises(ValueError, match='path'):
        shell_path(model, cover)
    curve = json.loads((STUDY / 'curve.json').read_bytes())
    assert (
        curve['protocol_sha256']
        == sha256((STUDY / 'curve_protocol.json').read_bytes()).hexdigest()
    )
    assert (
        curve['base_measurements_sha256']
        == sha256((STUDY / 'measurements.json').read_bytes()).hexdigest()
    )
    assert curve['open_path'] == path
    assert [
        round(float(Fraction(row['probe_nm'])) * 10, 2) for row in curve['levels']
    ] == [1.4, 1.8, 2, 2.02, 3, 4, 5]
    data = volumes.native_data(model, backend=backend)
    for row in curve['levels']:
        cut = data.at_probe(
            puw.quantity(float(Fraction(row['probe_nm'])), 'nm'), backend=backend
        )
        assert cut.dfn.parameters['result_key'] == row['result_key']
        regions = cut.dfn.region_graph['components']
        branches = row['sections']['whole']['branches']
        assert set(branches) == {str(c['id']) for c in regions}
        for key, selected in (('any_mouth', True), ('enclosed', False)):
            values = [
                list(map(Fraction, branches[str(c['id'])]))
                for c in regions
                if bool(c['opening_ids']) == selected
            ]
            assert list(map(Fraction, row['sections']['whole'][key])) == [
                sum(v[i] for v in values) for i in range(2)
            ]
    for name in ('whole', 'toward_cap', 'opposite_cap'):
        rows = [r['sections'][name] for r in curve['levels']]
        assert all(Fraction(row['any_mouth'][0]) > 0 for row in rows[:3])
        assert all(list(map(Fraction, row['any_mouth'])) == [0, 0] for row in rows[3:])
        for small, large in zip(rows, rows[1:]):
            for k in ('fit', 'any_mouth'):
                assert Fraction(small[k][0]) >= Fraction(large[k][1])
        assert Fraction(rows[3]['enclosed'][0]) > 0
