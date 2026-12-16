"""Independent profile checks and cut selection on curves with multiple crossings."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import aperture_study as study
from devtools.benchlab.aperture import Sections
from devtools.reference_validator.model import Box, Model, point, record_digest


def test_four_ring_reference_is_positive_until_contact():
    a = F(3, 8)
    assert study.reference(2 * a * a) is None
    control = study.reference(2 * a * a - F(1, 10**8))
    assert control is not None and control['area'].lower > 0
    assert control['box_width'].lower > 0
    with pytest.raises(ValueError):
        study.reference(a * a / 2)


def test_equal_arc_spacing_and_reversal_at_exact_station():
    path = list(map(point, [(0, 0, 0), (0, 3, 0), (4, 3, 0)]))
    samples = study.sample(path, 7)
    assert [x['position'] for x in samples] == [
        point((max(0, i - 3), min(3, i), 0)) for i in range(8)
    ]
    assert samples[3]['parameter'] == 1
    for i in range(8):
        assert study.normal(samples, i, 1) == study.normal(samples[::-1], 7 - i, 1)
    with pytest.raises(ValueError):
        study.sample([path[0], path[0]], 4)


def test_revisiting_a_plane_can_reach_another_aperture():
    model = Model.from_spheres(
        [(0, 0, 0)], [F(3, 2)], F(0), domain=Box(point((-3, -1, -3)), point((3, 1, 3)))
    )
    path = list(
        map(point, [(-2, 0, -2), (-2, 0, 0), (-2, 0, 2), (2, 0, 2), (2, 0, -2)])
    )
    cut = Sections(model).cut(path[1], (0, 0, 1))
    hits = study.intersections(cut, path)
    assert len(hits) == 2 and len(cut.parts) == 2
    assert hits[0]['parameter'] == '1' and hits[0]['patch'] == cut.selected
    assert hits[1]['parameter'] == '7/2' and hits[1]['patch'] != cut.selected
    with pytest.raises(ValueError, match='Blocked'):
        study.intersections(cut, [path[1], point((0, 0, 0))])


STRAIGHT = '0a6f63e7bd033db34f65db03f12ab6c6e5bf43518089df975327c93f6992e3cc'
BENT = '3994f639ffc5296b140a535f304a5bcefe20183e399c5183f63cf2d77054846a'


def _check_replay(saved, replay, digest):
    # The exposed-triangle integral changed at f4be2c4. Keep exact replay
    # for this implementation and require refinement of the original bounds.
    def compare(old, new, field=''):
        if old == new:
            return
        if isinstance(old, dict):
            assert old.keys() == new.keys()
            for key, value in old.items():
                compare(value, new[key], key)
        elif isinstance(old, list) and old and isinstance(old[0], (dict, list)):
            for a, b in zip(old, new, strict=True):
                compare(a, b, field)
        else:
            assert field in {'area_nm2', 'equivalent_nm', 'centroid_nm', 'widths_nm'}
            lo, hi = map(F, old)
            lower, upper = map(F, new)
            assert lo <= lower <= upper <= hi

    compare(saved, replay)
    assert record_digest(replay) == digest


def test_replay_rejects_overlapping_but_wider_bounds_and_moved_stations():
    for key in ('area_nm2', 'position_nm'):
        old = {key: ['1', '3']}
        new = {key: ['2', '4'] if key == 'area_nm2' else ['2', '3']}
        with pytest.raises(AssertionError):
            _check_replay(old, new, record_digest(new))


@pytest.mark.parametrize('case,digest', [('straight', STRAIGHT), ('bend', BENT)])
def test_archived_sections(case, digest):
    from hashlib import sha256

    saved = study._read(study.CASE / f'apertures_{case}_v1.json.gz', digest)
    assert (
        saved['protocol_sha256']
        == study.PROTOCOL
        == sha256((study.CASE / 'aperture_protocol.md').read_bytes()).hexdigest()
    )
    assert saved['case'] == case
    result = saved['results']
    if case == 'straight':
        assert saved['parent_sha256'] == study.study.PARENT
        _check_replay(
            result,
            study.replay('straight')['results'],
            '34c87d7872e3ee0f5893d9429b6ab5eea967bc82af7b82c6eee826553b7a5bdc',
        )
        return
    assert saved['parent_sha256'] == study.BEND
    source = study._read(study.CASE / 'interior_bound_v1.json.gz', study.BEND)
    path = study.study._path(source['metrics'])
    stations = study.sample(path, 16)
    assert result['key'] == source['key']
    assert result['model_sha256'] == source['model_sha256']
    rows = result['sections']
    assert [(c['span'], c['i']) for c in rows] == [
        (span, i) for span in (1, 2) for i in range(1, 16)
    ]
    for c in rows:
        i = c['i']
        assert c['normal'] == list(study.normal(stations, i, c['span']))
        assert c['position_nm'] == list(map(str, stations[i]['position']))
        assert c['arc_nm'] == stations[i]['arc_nm']
        assert c['hits'] == [
            dict(parameter=c['parameter'], patch=c['selected'], coplanar_next=False)
        ]
        assert c['parts'][c['selected']]['centroid_state'] == 'inside'
        for p in c['parts']:
            lo, hi = map(F, p['area_nm2'])
            assert 0 < lo <= hi <= lo + F(1, 10**12)
            for pair in (
                *p['centroid_nm'],
                *p['widths_nm'],
                p['equivalent_nm'],
                c['disk_nm'],
            ):
                lo, hi = map(F, pair)
                assert lo <= hi <= lo + F(1, 10**9)
    assert sum(len(c['parts']) > 1 for c in rows) == 26
    assert sum(p['centroid_state'] == 'blocked' for c in rows for p in c['parts']) == 21
    cut = Sections(study.study.bend_model()).cut(
        stations[8]['position'], rows[7]['normal']
    )
    assert study.intersections(cut, path) == rows[7]['hits']
    replay = study._record(cut)
    _check_replay(
        {k: rows[7][k] for k in replay},
        replay,
        'c7c116b168c0616a2d7db4c15799dc96f2ce6616a92939e72fd5298dbc3aec73',
    )


def test_aperture_reader_without_checkout(tmp_path, monkeypatch):
    import json
    import shutil
    from typing import Any

    for source in (
        study.CASE / 'apertures_straight_v1.json.gz',
        study.CASE / 'apertures_bend_v1.json.gz',
        study.CASE / 'interior_bound_v1.json.gz',
        study.study.catalog.PDBS[study.study.CASE],
    ):
        shutil.copyfile(source, tmp_path / source.name)
    monkeypatch.chdir(tmp_path)
    scope: dict[str, Any] = {}
    book = json.loads((study.CASE / 'inspect_apertures.ipynb').read_text())
    for cell in book['cells']:
        if cell['cell_type'] == 'code':
            assert cell['outputs'] and cell['execution_count']
            if 'plot' not in cell['metadata'].get('tags', []):
                exec(''.join(cell['source']), scope)
    assert 9.10 < scope['inner'] < 9.28396 < scope['outer'] < 9.46
    assert scope['counts'] == [104, 4]
    assert scope['minima'] == [(4, 8), (6, 8)]
    assert 1.849 < scope['ratio'] < 1.850
