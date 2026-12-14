"""Physical checks on the straight and curved corridor studies."""

import json
import shutil
from dataclasses import replace
from fractions import Fraction as F
from typing import Any

import pytest

from devtools.benchlab import axial_path as study
from devtools.benchlab import corridor_path as route
from devtools.benchlab import throat_volumes as tube
from topomt import pyunitwizard as puw

ARCHIVE = 'b38658ed1e55b509da07f9eb1433e7ca480e3fb7431d654eaef6c3ea05bd4fb4'


def _saved():
    return study._read(tube.CASE / 'axial_path_v1.json.gz', ARCHIVE)


def test_four_rings_match_the_exact_limit_and_survive_a_mesh_change():
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        rows = study.straight('narrow_interval', tube.sources()['narrow_interval'])
    assert rows == _saved()['straight']['narrow_interval']
    for stage in tube.STATES:
        record = rows[stage]
        metric = record['metrics']
        assert metric['length_nm'] == ['3/2'] * 2 and metric['tortuosity'] == ['1'] * 2
        lo, hi = map(F, metric['capacity_nm'])
        assert (lo + F(5, 16)) ** 2 <= F(9, 32) <= (hi + F(5, 16)) ** 2
        assert metric['atoms'] == [4, 5, 6, 7]
        assert metric['clear'] == (stage != 'upper')
        a, b = (record['meshes'][s] for s in ('16', '20'))
        if metric['clear']:
            assert a['throat']['patches'] and not b['throat']['patches']
            assert a['segments'] != b['segments']
            for row in (a, b):
                assert row['inferred'][0]['status'] == 'accepted'
                assert sorted(row['inferred'][0]['points_nm']) == sorted(
                    metric['points_nm']
                )
        else:
            assert not a['inferred'] and not b['inferred']
            assert not a['connected'] and not b['connected']


def test_bend_transfer_does_not_accept_a_shortcut():
    rows = study.bent()
    assert rows == _saved()['bent']
    row = rows['1.4']
    assert len(row['paths']['bend']['segments']) == 10
    assert F(row['paths']['bend']['metrics']['tortuosity'][0]) > 1
    for record in rows.values():
        assert not record['paths']['end_chord']['metrics']['clear']
        assert all(r['status'] != 'accepted' for r in record['inferred'])
    assert not rows['3.0']['paths']['bend']['metrics']['clear']
    (proposal,) = row['distance_routes']
    assert proposal['separation'] == 55
    assert not proposal['trials']['1']['clear']
    assert proposal['selected'] in ('2', '4', '8')
    assert len(proposal['segments']) == int(proposal['selected'])
    assert set(proposal['openings']) == set(row['paths']['bend']['openings'])
    assert not rows['3.0']['distance_routes']
    trial = proposal['trials'][proposal['selected']]
    assert trial['limits'][0]['t'] == '1'
    paired = row['matched_ends']['metrics']
    assert paired['points_nm'][1:-1] == trial['points_nm'][1:-1]
    assert (
        paired['points_nm'][::8] == row['paths']['bend']['metrics']['points_nm'][::10]
    )
    assert paired['atoms'] == [56] and paired['clear']
    assert F(trial['capacity_nm'][1]) < F(paired['capacity_nm'][0])
    assert F(paired['capacity_nm'][1]) < F(
        row['paths']['bend']['metrics']['capacity_nm'][0]
    )


def test_reject_a_blocked_throat_even_when_both_ends_are_free():
    model = replace(tube.parent.fixture('throat_first'), probe=F(0.21783037185668946))
    data = tube.native_data(model, backend='python')
    with pytest.raises(ValueError, match='Obstructed'):
        route.trace(model, data, [(-0.75, 0, 0), (0.75, 0, 0)])


def test_frozen_protocols_and_mesh_pairs():
    from hashlib import sha256
    from pathlib import Path

    record = _saved()
    protocol = tube.CASE / 'axial_path_protocol.md'
    follow = (
        Path(study.__file__).resolve().parents[2]
        / 'devguide/DFND/corridor_bend_protocol.md'
    )
    assert (
        sha256(protocol.read_bytes()).hexdigest()
        == record['protocol_sha256']
        == study.PROTOCOL
    )
    assert (
        sha256(follow.read_bytes()).hexdigest()
        == record['follow_up_sha256']
        == study.FOLLOW_UP
    )
    assert record['volumes_sha256'] == study.VOLUMES
    assert record['bend_sha256'] == study.BEND
    assert record['straight'].keys() == tube.sources().keys()
    for rows in record['straight'].values():
        for k, row in rows.items():
            assert set(row['meshes']) == {'16', '20'}
            assert row['metrics']['limits'] == [
                dict(segment=0, t='1/3', atoms=[4, 5, 6, 7], arc_nm=['1/2'] * 2)
            ]
            for mesh in row['meshes'].values():
                assert mesh['connected'] == (k != 'upper')
                assert bool(mesh['inferred']) == mesh['connected']


def test_portable_notebook_checks_both_inputs(tmp_path, monkeypatch):
    nb = json.loads((tube.CASE / 'inspect_axial_path.ipynb').read_text())
    for f in (
        tube.CASE / 'axial_path_v1.json.gz',
        study.catalog.PDBS['curved_tube_120'],
    ):
        shutil.copyfile(f, tmp_path / f.name)
    monkeypatch.chdir(tmp_path)
    cells = [c for c in nb['cells'] if c['cell_type'] == 'code']
    namespace: dict[str, Any] = {}
    for i, cell in enumerate(cells, 1):
        assert cell['outputs'] and cell['execution_count'] == i
        if 'plot' not in cell['metadata'].get('tags', []):
            exec(''.join(cell['source']), namespace)
    assert namespace['paths'] == _saved()['bent']['1.4']
    for name in ('axial_path_v1.json.gz', 'curved_tube_120.pdb'):
        path = tmp_path / name
        original = path.read_bytes()
        path.write_bytes(b'changed')
        with pytest.raises(ValueError, match='Unexpected'):
            exec(''.join(cells[0]['source']), {})
        path.write_bytes(original)
