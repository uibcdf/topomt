"""Independent checks for the uniform lattice and its longitudinal sections."""

from dataclasses import replace
from fractions import Fraction as F
from math import isqrt

import numpy as np
import pytest

from devtools.benchlab import strip_coverage_reference as ref
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read


def test_periodic_length_handles_an_empty_span_and_truncated_last_period():
    s = ref.SCALE
    stop = np.array([0, s, 2 * s + s // 8, 2 * s + s // 2, 3 * s])
    gap = np.array([0, 0, s // 4, s // 4, s // 2])
    assert ref.free_length(stop, gap).tolist() == [0, s, s, 5 * s // 4, 0]


def test_integer_sqrt_certifies_rounding_even_at_the_edge_of_a_square():
    k = ref.SCALE + 7
    values = np.array([-1, 0, 1, k * k - 1, k * k, k * k + 1])
    roots = ref.root_floor(values)
    assert roots.tolist() == [isqrt(max(0, v)) for v in values]


def test_uniform_wall_proof_rejects_a_missing_atom_or_wrong_scale():
    model, _, _ = controls.fixture('wide')
    ref.check_geometry(model, 6, 3)
    for bad in (replace(model, atoms=model.atoms[1:]), replace(model, probe=F(1, 4))):
        with pytest.raises(ValueError):
            ref.check_geometry(bad, 6, 3)
    with pytest.raises(ValueError):
        ref.check_geometry(model, 6, 2)


def test_integration_boxes_enclose_a_fully_clear_inner_prism_and_refine():
    model, bank, strips = controls.fixture('wide')
    half = strips[0][0][1]
    for dimension in [2, 3]:
        coarse, fine = [
            ref.measure(6, bank, model.probe, (half,), dimension, n) for n in (8, 64)
        ]
        height = 4 * controls.PITCH - controls.RADIUS - model.probe
        width = 2 * (bank * controls.PITCH - controls.RADIUS - model.probe)
        core = 2 * half * width * height ** (dimension - 2)
        assert core <= fine[1][1]
        assert fine[1][1] < fine[0][0]
        for (a, b), (c, d) in zip(coarse, fine, strict=True):
            assert 0 < a <= c < d <= b and d - c < b - a


def test_slab_ending_inside_a_free_period_is_analytic_on_the_nearest_wall():
    # No side wall at y=0 or floor at the roof. Only the end caps matter.
    model, _, _ = controls.fixture('wide')
    radius = (controls.RADIUS + model.probe) / controls.PITCH
    total = 6 - radius

    def fixed(n):
        d = np.array([n * ref.SCALE])
        return d, d, 0 * d, 0 * d

    lo, hi = ref.line_bounds(6, int((radius * ref.SCALE) ** 2), fixed(3), fixed(4))
    assert F(int(lo[0][0]), ref.SCALE) <= total <= F(int(hi[0][0]), ref.SCALE)


def test_repeated_half_periods_preserve_the_full_grid():
    for extent in (2, 3, 4):
        cells, weights = ref._cells(16, extent)
        assert sum(weights) == 16 * extent - 8
        # Compare the reflected lattice coordinates with direct enumeration.
        for offset in (0, 1):
            endpoints = np.arange(8, 16 * extent + 1)
            distance = abs((endpoints + 8) % 16 - 8)
            direct = (np.minimum, np.maximum)[offset](distance[1:], distance[:-1])
            assert np.array_equal(
                np.sort(np.repeat(cells[2 + offset], weights)),
                np.sort(direct) * (ref.SCALE // 16),
            )


def test_frozen_extensions_keep_local_names_and_leave_both_ends_uncovered():
    report = _read(
        ref.ROOT / 'strip_coverage_reference_v1.json.gz',
        'b35223ab6a08b58fe598614dfafec8abacf016dca44a5a06b061cff5ce4445e2',
    )
    assert report['protocol_sha256'] == ref.PROTOCOL
    assert report['source_sha256'] == ref.SOURCE
    for case, shape in zip(
        ref.CASES, ('groove_candidate', 'cleft_candidate', 'unresolved'), strict=True
    ):
        for cut, probe in zip(report['cases'][case], controls.PROBES, strict=True):
            assert F(cut['probe_nm']) == probe
            assert cut['shape'] == [shape, shape]
            for measure in ('opening_nm2', 'volume_nm3'):
                for phase in ('original', 'extended'):
                    row = cut[measure][phase]
                    assert 0 < F(row['core']) < F(row['slab'][0])
                    assert F(row['each_end'][0]) > 0
                    for k, interval in row.items():
                        if k.endswith('_fraction'):
                            lo, hi = map(F, interval)
                            assert 0 < lo <= hi < 1 and hi - lo <= ref.LIMIT


def test_proof_replays_both_lateral_witnesses_before_accepting_the_strip():
    model, _, _ = controls.fixture('wide')
    first = ref.inputs()['wide'][0]
    row = ref.reference_cut('wide', model.probe, first)
    assert len(row['end_witnesses_nm']) == 2
    for name in ('opening_nm2', 'volume_nm3'):
        original, extended = row[name]['original'], row[name]['extended']
        assert F(original['slab_fraction'][1]) < F(extended['slab_fraction'][0])
        for record in (original, extended):
            for key in (
                'core_fraction',
                'slab_fraction',
                'residual_fraction',
                'ends_fraction',
            ):
                a, b = map(F, record[key])
                assert 0 < a <= b < 1
                assert b - a <= F(1, 500)
    with pytest.raises(ValueError):
        ref.reference_cut(
            'wide', model.probe, dict(first, model_sha256='another source')
        )
