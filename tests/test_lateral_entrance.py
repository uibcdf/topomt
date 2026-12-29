"""Compare access along the exposed course and across two matched entrances."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import lateral_reference as lateral
from devtools.benchlab import terminal_recess as replay
from devtools.benchlab.trench_approach import direct_fraction
from devtools.benchlab.trench_recess import PROBES, fixture


def test_live_lateral_closure_keeps_both_ends_open():
    capture = replay.observe(PROBES[2], 'python', case='lateral')
    loc = capture['positions']
    assert loc['before']['access'] == 'open' and loc['after']['access'] == 'enclosed'
    assert loc['neck']['fit'] == 'contact'
    assert loc['neck']['feature_id'] is None
    assert all(
        loc[k]['feature_id'] == loc['before']['feature_id']
        for k in ('west', 'east', 'middle')
    )
    assert loc['after']['feature_id'] == loc['recess']['feature_id']
    assert capture['slices']['neck']['status'] == 'unavailable'
    assert sorted(capture['families'].values()) == ['mouth', 'pocket', 'void']
    assert capture['state']['dry_cells']
    assert capture['reference_sha256'] == lateral.DIGESTS[PROBES[2]]


@pytest.mark.parametrize('probe', PROBES[:2])
def test_public_route_queries_distinguish_a_turn_from_loss_of_access(probe):
    row = replay.receipt(probe, case='lateral')
    for case in ('terminal', 'lateral'):
        runs = row['approaches'][case]
        direct = [
            u for u in range(-2, 3) if runs[f'direct_{u}']['status'] == 'measured'
        ]
        if case == 'terminal':
            assert direct == [-2, -1, 0, 1, 2]
        else:
            assert direct == ([-1, 0, 1] if probe == PROBES[0] else [0])
            for u in (-2, 2):
                assert runs[f'direct_{u}']['reason'] == 'blocked_route'
        for u in (-2, 2):
            assert runs[f'via_middle_{u}']['status'] == 'measured'


def _agree(a, b):
    lo, hi = zip(tuple(map(F, a)), tuple(map(F, b)), strict=True)
    assert max(lo) <= min(hi)


def _by_center(case, probe, part):
    model = fixture(case, probe)
    return {model.atoms[int(i)].center: area for i, area in part['walls_nm2'].items()}


def _totals(areas):
    return [sum(map(F, values)) for values in zip(*areas.values(), strict=True)]


def _match_sides(probe, parts):
    lateral_course, lateral_recess = [
        parts[1][k]['walls_nm2'] for k in ('course', 'recess')
    ]
    assert lateral_course.keys() & lateral_recess.keys() == {'96', '117', '118', '139'}
    for side in ('course', 'recess'):
        end, bank = [p[side] for p in parts]
        _agree(end['volume_nm3'], bank['volume_nm3'])
        assert (
            len(end['opening_ids']) == len(bank['opening_ids']) == int(side == 'course')
        )
        left = _by_center('terminal', probe, end)
        right = _by_center('lateral', probe, bank)
        _agree(_totals(left), _totals(right))
        if side == 'recess':
            assert len(left) == len(right) == 32
            assert {lateral.move(p) for p in left} == set(right)
            for p, area in left.items():
                _agree(area, right[lateral.move(p)])
        else:
            common = left.keys() & right.keys()
            assert len(common) == 59
            changed = {
                p
                for p in common
                if max(F(left[p][0]), F(right[p][0]))
                > min(F(left[p][1]), F(right[p][1]))
            }
            assert len(changed) == 8


@pytest.mark.parametrize('probe', PROBES)
def test_moving_the_neck_preserves_the_interior_but_changes_the_course_support(probe):
    end = replay.receipt(probe)
    bank = replay.receipt(probe, case='lateral')
    assert end['families'] == bank['families']
    assert end['state']['wet_key'] != bank['state']['wet_key']
    assert end['state']['dry_key'] != bank['state']['dry_key']
    for name in end['positions']:
        a, b = [row['positions'][name] for row in (end, bank)]
        assert (a['fit'], a['access'], a['hull']) == (b['fit'], b['access'], b['hull'])
    if probe in PROBES[:2]:
        for name in ('before', 'neck', 'after'):
            cuts = [row['slices'][name] for row in (end, bank)]
            assert all(cut['status'] == 'separating' for cut in cuts)
            _agree(cuts[0]['area_nm2'], cuts[1]['area_nm2'])
            _match_sides(probe, [cut['parts'] for cut in cuts])
    else:
        assert 'approaches' not in bank
        separate = []
        for row in (end, bank):
            parts = {
                'course' if p['opening_ids'] else 'recess': p
                for p in row['parents'].values()
            }
            separate.append(parts)
        _match_sides(probe, separate)


def test_figure_marks_the_same_five_stations_as_the_clearance_queries():
    pytest.importorskip('matplotlib')
    from matplotlib.patches import Rectangle

    from devtools.benchlab.plot_lateral_recess import panel

    fig = panel()
    view, bands = fig.axes
    assert view.get_aspect() == 1
    assert len(bands.patches) == 3
    for bar, (case, probe) in zip(
        bands.patches,
        (('terminal', PROBES[0]), ('lateral', PROBES[0]), ('lateral', PROBES[1])),
        strict=True,
    ):
        assert isinstance(bar, Rectangle)
        fraction = direct_fraction(case, probe)
        assert bar.get_width() == pytest.approx(10 * float(fraction.lower))
        rows = replay.receipt(probe, case='lateral')['approaches'][case]
        for u in range(-2, 3):
            included = abs(2.5 * u) <= bar.get_width() / 2
            assert included == (rows[f'direct_{u}']['status'] == 'measured')


def test_reader_can_reproduce_the_turn_on_a_live_capture(capsys):
    page = (lateral.CASE / 'lateral.md').read_text()
    example = page.split('```python\n', 1)[1].split('```', 1)[0]
    topo, raw = replay._capture(fixture('lateral', PROBES[1]), 'python')
    assert (
        replay._state(topo, raw) == replay.receipt(PROBES[1], case='lateral')['state']
    )
    capsys.readouterr()
    exec(example, dict(topography=topo))
    assert capsys.readouterr().out.splitlines() == [
        'unavailable blocked_route',
        'measured None',
    ]


@pytest.mark.parametrize('probe', PROBES[:2])
def test_reader_numbers_come_from_the_open_lateral_neck(probe):
    row = replay.receipt(probe, case='lateral')
    section = row['slices']['neck']

    def rounded(pair, scale, digits):
        a, b = [f'{float(F(x) * scale):.{digits}f}' for x in pair]
        assert a == b
        return a

    volume = rounded(section['parts']['recess']['volume_nm3'], 1000, 3)
    area = rounded(section['area_nm2'], 100, 3)
    span = direct_fraction('lateral', probe)
    percent = rounded((span.lower, span.upper), 100, 2)
    line = f'| {float(probe * 10)} | {area} | {volume} | 100% | {percent}% |'
    assert line in (lateral.CASE / 'lateral.md').read_text().splitlines()
