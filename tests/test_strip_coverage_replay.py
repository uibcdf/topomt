"""Check the three longitudinal sectors without inferring ownership from volume."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import strip_coverage_reference as ref
from devtools.benchlab import strip_coverage_replay as replay
from devtools.benchlab import wet_morphology_controls as controls
from devtools.benchlab.asymmetric_chamber import _read


def _partition():
    return dict(
        status='separating',
        blocked_portals=[7, 8],
        portals={
            7: dict(plane_id=0, part_ids=[3, 5]),
            8: dict(plane_id=1, part_ids=[5, 4]),
        },
        parts={
            3: dict(sector=[-1, -1]),
            4: dict(sector=[1, 1]),
            5: dict(sector=[1, -1]),
        },
        remaining_components=[
            dict(part_ids=[i], opening_ids=[42], boundary_portal_ids=b)
            for i, b in ((4, [8]), (5, [8, 7]), (3, [7]))
        ],
    )


def test_same_opening_belongs_to_both_ends_and_the_middle():
    result = replay.ordered_parts(_partition(), 42)
    assert [row['part_ids'] for row in result] == [[3], [5], [4]]


@pytest.mark.parametrize(
    'change', ['mouth', 'sector', 'incident', 'plane', 'missing', 'repeated']
)
def test_equal_volume_or_a_valid_sibling_cannot_mask_wrong_ownership(change):
    trial = _partition()
    if change == 'mouth':
        trial['remaining_components'][0]['opening_ids'] = [12]
    if change == 'sector':
        trial['parts'][4]['sector'] = [-1, -1]
    if change == 'incident':
        trial['portals'][7]['part_ids'] = [3, 4]
    if change == 'plane':
        trial['portals'][8]['plane_id'] = 0
    if change == 'missing':
        trial['remaining_components'][1]['boundary_portal_ids'] = [7]
    if change == 'repeated':
        trial['remaining_components'].append(trial['remaining_components'][0])
    with pytest.raises(ArithmeticError):
        replay.ordered_parts(trial, 42)


def test_outer_interval_must_be_narrow_and_agree_with_independent_bounds():
    assert replay.checked((F(1), F(1)), ['9/10', '11/10']) == ['1', '1']
    for pair in ((0, 0), (2, 2), (1, F(101, 100)), (F(11, 10), F(9, 10))):
        with pytest.raises(ArithmeticError):
            replay.checked(pair, ['9/10', '11/10'])


def test_equal_ends_in_the_compact_and_narrow_cuts_have_the_same_atomic_environment():
    # The slab outside each strip ends at the first complete transverse
    # sheet. Keep every atom that can touch that slab at either probe.
    def sites(case, side):
        model, _, strips = controls.fixture(case)
        limit = controls.RADIUS + max(controls.PROBES)
        half = strips[0][0][1]
        wall = (2 if case == 'compact' else 6) * ref.P
        assert wall - half == F(8, 5) * ref.P
        return {
            (side * x - half, y, z, a.radius)
            for a in model.atoms
            for x, y, z in [a.center]
            if half - limit <= side * x <= wall + limit
        }

    assert (
        sites('narrow', 1)
        == sites('compact', 1)
        == sites('compact', -1)
        == sites('narrow', -1)
    )
    compact = controls.fixture('compact')[0]
    assert {(x, y, z) for x, y, z in (a.center for a in compact.atoms)} == {
        (y, x, z) for x, y, z in (a.center for a in compact.atoms)
    }


def test_replays_retain_the_measured_walls_and_partition_of_the_original_parent():
    reference = _read(
        ref.ROOT / 'strip_coverage_reference_v1.json.gz', replay.REFERENCE
    )
    cases = reference['cases']
    saved = ref.inputs()
    ends = {}
    for case in ref.CASES:
        evidence = _read(
            ref.ROOT / f'strip_coverage_{case}_v1.json.gz', replay.REPLAYS[case]
        )
        assert evidence['case'] == case
        assert evidence['reference_sha256'] == replay.REFERENCE
        assert evidence['matched_backends'] == ['python', 'rust']
        for row, anchor, bound in zip(
            evidence['cuts'], saved[case], cases[case], strict=True
        ):
            assert (
                row['model_sha256'] == anchor['model_sha256'] == bound['model_sha256']
            )
            assert row['graph']['result_key'] == anchor['result_key']
            assert (
                row['dry_cells'] > 0
                and row['graph']['wet_key'] != row['graph']['dry_key']
            )
            assert (row['parent'], row['mouth']) == (
                anchor['strict_parent'],
                anchor['mouth'],
            )
            assert row['original']['opening_ids'] == [[row['opening_id']]] * 3
            for name in ('opening_nm2', 'volume_nm3'):
                replay.checked(tuple(row[name]), bound[name]['total'])
            left, middle, right = row['original']['volumes_nm3']
            replay.checked(tuple(left), right)
            replay.checked(tuple(left), bound['volume_nm3']['original']['each_end'])
            replay.checked(tuple(middle), bound['volume_nm3']['original']['slab'])
            ends[case, row['probe_nm']] = left
    for probe in controls.PROBES:
        replay.checked(tuple(ends['narrow', str(probe)]), ends['compact', str(probe)])


def test_figure_keeps_the_original_ends_and_labels_volume_separately():
    from devtools.benchlab.plot_strip_coverage import draw

    axes = draw().axes
    assert len(axes) == 6
    for plan, bars in zip(axes[::2], axes[1::2], strict=True):
        assert plan.get_aspect() == 1
        for i in range(2):
            assert sum(c[i].get_width() for c in bars.containers) == pytest.approx(100)
        core, _, ends = bars.containers
        assert core[0].get_width() < core[1].get_width()
        assert ends[0].get_width() > ends[1].get_width() > 0
    assert axes[5].containers[2][0].get_width() > 60
