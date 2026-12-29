"""Check entrance ownership and the three reported alternatives in BenchLab."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import terminal_recess as replay
from devtools.benchlab import terminal_reference as ref
from devtools.benchlab.trench_recess import PROBES


def _display(interval, scale):
    lo, hi = (round(F(v) * scale * 1000) for v in interval)
    assert lo == hi
    return f'{lo // 1000}.{lo % 1000:03d}'


@pytest.mark.parametrize('probe', PROBES)
def test_reader_rounds_the_original_intervals_once(probe):
    row = replay.receipt(probe)
    lines = (ref.CASE / 'index.md').read_text().splitlines()
    radius = str(float(probe * 10))
    owners = [row['positions'][k]['feature_id'] for k in ('middle', 'recess')]
    volumes = {
        r['feature_id']: _display(r['volume_nm3'], 1000)
        for r in row['parents'].values()
    }
    trapped = '0' if owners[0] == owners[1] else volumes[owners[1]]
    assert (
        f'| {radius} | `{owners[0]}` | `{owners[1]}` | {volumes[owners[0]]} | {trapped} |'
        in lines
    )
    if probe < ref.H / 2:
        for name, section in row['slices'].items():
            x = float(ref.positions()[name][0] * 10)
            left, right = [section['parts'][k] for k in ('course', 'recess')]
            wall = [
                sum(map(F, values))
                for values in zip(*right['walls_nm2'].values(), strict=True)
            ]
            cells = [
                radius,
                f'{x:g}',
                _display(section['area_nm2'], 100),
                _display(left['volume_nm3'], 1000),
                _display(right['volume_nm3'], 1000),
                _display(wall, 100),
            ]
            assert '| ' + ' | '.join(cells) + ' |' in lines


def test_figure_tracks_the_recess_owner_and_the_entrance_area():
    pytest.importorskip('matplotlib')
    from devtools.benchlab.plot_terminal_recess import panel

    for probe, area, owner in zip(
        PROBES,
        [0.411648, 0.099944, 0, 0],
        ['POC-1', 'POC-1', 'VOI-1', 'VOI-1'],
        strict=True,
    ):
        measured, fid = panel(probe)
        assert measured == pytest.approx(area, abs=5e-7)
        assert fid == owner


def test_reader_queries_an_internal_portal_and_the_originating_wall():
    from devtools.benchlab.trench_recess import fixture
    from devtools.benchlab.well_collar import build_network
    from topomt.dfnd import DFNDQuery
    from topomt.dfnd.api import _topography_from_dfnd_result

    page = ref.CASE / 'index.md'
    _, block = page.read_text().split('```python\n')
    net = build_network(fixture('terminal', PROBES[0]))
    raw = net.get_topography(
        query=DFNDQuery(
            probe_radius=float(PROBES[0]),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        workers=1,
        backend='python',
    )
    topography = _topography_from_dfnd_result(None, net, raw)
    namespace: dict = {'topography': topography}
    exec(compile(block.split('```', 1)[0], str(page), 'exec'), namespace)
    assert namespace['exits'] == [[1], []]
    assert namespace['interior_id'] == 'POC-1'
    assert len(namespace['site_ids']) == 32
    assert len(topography.features) == 2


def test_capture_and_independent_ownership_at_exact_neck_contact():
    row = replay.observe(PROBES[2], 'python')
    assert row['positions']['neck']['fit'] == 'contact'
    assert row['positions']['before']['access'] == 'open'
    assert row['positions']['after']['access'] == 'enclosed'
    assert (
        row['positions']['after']['feature_id']
        == row['positions']['recess']['feature_id']
    )
    assert row['slices']['neck']['status'] == 'unavailable'
    assert row['state']['dry_cells']
    assert sorted(row['families'].values()) == ['mouth', 'pocket', 'void']


def test_separation_requires_an_interior_without_a_second_way_out():
    sides: list[dict] = [
        dict(side='negative', opening_ids=[3]),
        dict(side='positive', opening_ids=[]),
    ]
    cut: dict = dict(
        status='separating',
        portals={4: dict(part_ids=[0, 1])},
        selected_portal=4,
        parts=dict(enumerate(sides)),
        remaining_components=[
            dict(part_ids=[i], opening_ids=row['opening_ids'])
            for i, row in enumerate(sides)
        ],
    )
    assert replay.entrance(cut, 3) == cut['portals'][4]
    sides[1]['opening_ids'].append(3)
    with pytest.raises(ArithmeticError):
        replay.entrance(cut, 3)
    sides[1]['opening_ids'].clear()
    cut['portals'][5] = dict(part_ids=[0, 1])
    with pytest.raises(ArithmeticError):
        replay.entrance(cut, 3)


@pytest.mark.parametrize('probe', PROBES)
def test_saved_ownership_and_exposed_course(probe):
    row = replay.receipt(probe)
    saved = ref.read(probe)
    assert row['witnesses']['reference_regions'] == saved['full']['regions']
    assert row['witnesses']['reference_openings'] == 1
    assert row['positions']['recess']['access'] == (
        'open' if probe < ref.H / 2 else 'enclosed'
    )
    for name in ('course', 'exit_west', 'exit_middle', 'exit_east'):
        assert row['routes'][name]['status'] == 'measured'
        assert row['routes'][name]['capacity_nm'] == ['1/4', '1/4']
    assert row['routes']['approach']['capacity_nm'] == ['1/8', '1/8']
    assert (row['routes']['approach']['status'] == 'measured') == (probe < ref.H / 2)
    assert row['positions']['neck']['fit'] == (
        'free' if probe < ref.H / 2 else 'contact' if probe == ref.H / 2 else 'overlap'
    )
    assert row['families'][row['mouth']] == 'mouth'
    s = saved['slices']['neck']['wall_atoms']
    for label, parent in row['parents'].items():
        free = bool(saved['full']['incidence'][label])
        assert row['families'][parent['feature_id']] == ('pocket' if free else 'void')
        expected = set(s['course'] if free else s['recess'])
        if probe < ref.H / 2:
            expected.update(s['recess'])
        assert set(map(int, parent['walls_nm2'])) == expected


@pytest.mark.parametrize('probe', PROBES[:2])
def test_clipped_volume_area_and_lining_changes(probe):
    row = replay.receipt(probe)
    saved = ref.read(probe)
    (whole,) = row['parents'].values()
    before, neck, after = [row['slices'][k] for k in ref.PLANES]
    assert F(before['area_nm2'][0]) > F(neck['area_nm2'][1])
    assert F(after['area_nm2'][0]) > F(neck['area_nm2'][1])
    for k, cut in row['slices'].items():
        assert cut['status'] == 'separating'
        front, back = [cut['parts'][side] for side in ('course', 'recess')]
        assert front['opening_ids'] == [row['opening']] and back['opening_ids'] == []
        a, b = map(F, cut['area_nm2'])
        arc = ref.area(probe, k)
        assert max(a, arc.lower) <= min(b, arc.upper)
        total_lo, total_hi = map(F, saved['full']['volume_nm3'])
        dist_lo, dist_hi = map(F, saved['slices'][k]['distal']['volume_nm3'])
        left_lo, left_hi = map(F, front['volume_nm3'])
        right_lo, right_hi = map(F, back['volume_nm3'])
        assert max(dist_lo, right_lo) <= min(dist_hi, right_hi)
        assert max(left_lo, total_lo - dist_hi) <= min(left_hi, total_hi - dist_lo)
        assert max(left_lo + right_lo, total_lo) <= min(left_hi + right_hi, total_hi)
        assert (
            set(whole['walls_nm2'])
            == front['walls_nm2'].keys() | back['walls_nm2'].keys()
        )
    for side in ('course', 'recess'):
        first, last = [r['parts'][side]['walls_nm2'] for r in (before, after)]
        assert first.keys() == last.keys()
        changed = {
            i
            for i in first
            if F(first[i][0]) > F(last[i][1]) or F(last[i][0]) > F(first[i][1])
        }
        assert changed == {'124', '127', '128', '131'}
