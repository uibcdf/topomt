"""Compare geometric capacity motifs with independent tube certificates."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise
from math import inf, nextafter

import pytest

from devtools.benchlab import tube_core_fields as study
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.reference_validator.model import point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt.dfnd import available_dfnd_backends


def _overlaps(a, b):
    lo, hi = map(F, a)
    a, b = map(F, b)
    return max(a, lo) <= min(b, hi)


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', study.CASES)
def test_axial_capacity_locates_both_peaks_and_the_throat(case, backend):
    model = study.fixture(0.215, case)
    topo, raw, (parent,), _ = _capture(model, backend)
    before = _state(topo, raw), topo.to_records()
    result = topo.get_feature_axial_capacity(parent.feature_id, backend=backend)
    assert result['status'] == 'resolved'
    assert result['feature_id'] == parent.feature_id
    assert result['scientific_attribution']['references']
    ref = study.analytic_reference()
    x1, x2 = map(F, ref['peak_abs_x_nm'])
    centers = {}
    for name, expected, peak in zip(
        ('left', 'right'),
        [(-x2, -x1), (x1, x2)],
        result['cores'],
        strict=True,
    ):
        assert _overlaps(peak['position_interval_nm'][0], expected)
        assert peak['position_interval_nm'][1:] == [['0', '0'], ['0', '0']]
        assert _overlaps(peak['capacity_interval_nm'], ref['peak_clearance_nm'])
        assert peak['region_ids']
        assert peak['first_join_throat_indices'] == [0]
        assert _overlaps(
            peak['first_join_capacity_interval_nm'], ref['throat_clearance_nm']
        )
        prominence = [
            F(ref['peak_clearance_nm'][i]) - F(ref['throat_clearance_nm'][1 - i])
            for i in (0, 1)
        ]
        assert _overlaps(peak['prominence_interval_nm'], prominence)
        assert peak['support']['region_ids']
        assert F(peak['first_join_capacity_interval_nm'][1]) < F(
            peak['support']['probe_radius_nm']
        )
        assert len(peak['support']['opening_ids']) == 1
        centers[name] = point(tuple(map(F, peak['witness_nm'])))
        for radius, fits in zip(peak['probe_bracket_nm'], (True, False), strict=True):
            changed = study.fixture(radius, case)
            assert point_is_free(changed, centers[name]) is fits

    first, second = result['cores']
    assert first['probe_bracket_nm'] == second['probe_bracket_nm']
    for radius, expected in zip(first['probe_bracket_nm'], (2, 0), strict=True):
        changed = study.fixture(radius, case)
        reference = CheckedTopology(changed, topology_certificate(changed))
        assert reference.result['n_components'] == expected

    (throat,) = result['throats']
    assert throat['position_nm'] == ['0', '0', '0']
    assert set(throat['atom_indices']) == {
        a.source_id for a in model.atoms if a.center[0] == 0
    }
    assert set(result['contained_atom_indices']) == set(
        ref['buried_containment'] if case == 'buried' else ()
    )
    assert _overlaps(throat['capacity_interval_nm'], ref['throat_clearance_nm'])
    low, high = throat['passing_probe_nm'], throat['failing_probe_nm']
    assert nextafter(low, inf) == high
    assert (
        throat['passing']['component_ids'][0] == throat['passing']['component_ids'][1]
    )
    assert (
        throat['failing']['component_ids'][0] != throat['failing']['component_ids'][1]
    )
    assert throat['passing']['route']['region_ids']
    assert throat['failing']['route'] is None
    assert len(throat['routes_nm']) >= 2
    for radius, connected in ((low, True), (high, False)):
        changed = study.fixture(radius, case)
        checked = CheckedTopology(changed, topology_certificate(changed))
        trial = checked.query_anchors(anchors=centers, pairs=[('left', 'right')])
        assert trial['pairs'][0]['connected'] is connected
        if connected:
            for route in throat['routes_nm']:
                locations = [point(tuple(map(F, p))) for p in route]
                assert point((0, 0, 0)) in locations
                assert all(
                    segment_is_free(changed, a, b) for a, b in pairwise(locations)
                )
    assert (_state(topo, raw), topo.to_records()) == before


def test_uneven_ring_abstains_while_the_channel_is_still_accessible():
    model = study.fixture(0.215, 'original')
    atom = model.atoms[0]
    uneven = replace(
        model, atoms=(replace(atom, radius=atom.radius + F(1, 1024)), *model.atoms[1:])
    )
    topo, _, (parent,), _ = _capture(uneven, 'python')
    assert parent.feature_type == 'channel'
    result = topo.get_feature_axial_capacity(parent.feature_id, backend='python')
    assert result['status'] == 'unavailable'
    assert result['reason'] == 'unsupported_transverse_rings'
    assert result['cores'] == [] and result['throats'] == []
