"""Recheck route evidence without relying on the graph used for selection."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import corridor_path as route
from devtools.benchlab import helical_clipped as clipped
from devtools.benchlab import helical_receiving as check
from devtools.benchlab import throat_volumes as tube
from devtools.reference_validator.model import point


@pytest.mark.parametrize('factory', [tube.parent, tube.ref])
def test_filtered_incidence_matches_exhaustive_trace_including_edge_contacts(factory):
    model = factory.fixture('narrow_interval')
    data = tube.native_data(model, backend='python')
    path = [point((-0.75, 0, 0)), point((0, 0, 0)), point((0.75, 0, 0))]
    oracle = route.trace(model, data, path)
    result = check.passage(model, data, path)
    assert all(result[k] == oracle[k] for k in ('component', 'segments', 'openings'))
    with pytest.raises(ValueError):
        check.passage(model, data, [path[0], model.atoms[1].center, path[-1]])


def test_clipped_paths_include_shortcut_and_share_one_strict_limit():
    result = check.archive()
    low, high = result['profiles'].values()
    assert low['bound']['upper'] == high['bound']['upper']
    for name, row in result['profiles'].items():
        prior = clipped.source(name)
        assert prior['automatic']['status'] == 'gap'
        assert row['bound']['critical'] and row['key'] == prior['key']
        for kind in ('automatic', 'fixed'):
            assert row[kind]['status'] == 'attained'
            wide = row[kind]['trials']['widest']
            assert wide['metrics'] == prior[kind]['trials']['widest']['metrics']
            assert wide['metrics']['d2_nm2'] == row['bound']['upper']['d2_nm2']
            assert wide['metrics']['atoms'] == [111, 114, 134]
            assert not wide['boundary_vertices']
    assert (
        low['automatic']['trials']['widest']['metrics']
        == high['automatic']['trials']['widest']['metrics']
    )
    short = low['fixed']['trials']['ray_0']
    assert short['boundary_vertices'] and short['metrics']['clear']
    ref = clipped.source('1_4')['reference'][clipped.study.CHECKED]
    assert F(short['metrics']['length_nm'][1]) < F(ref['length_nm'][0])
    assert short['metrics']['projection']['crossings'] == 0
    assert ref['projection']['crossings'] == 1
    assert F(short['metrics']['capacity_nm'][1]) < F(ref['capacity_nm'][0])


def test_all_selected_passages_retain_the_original_graph_and_two_terminals():
    from devtools.benchlab.asymmetric_chamber import _read

    saved = _read(
        clipped.study.CASE / 'passages_v1.json.gz',
        'd5abe979b4f5beb06ac2c03d19703ad21bc439fb900c1d22007eaa5cba873ddd',
    )
    assert saved['source_sha256'] == check.CLIPPED
    studies = check.archive()['profiles']
    for label, records in saved['profiles'].items():
        prior = clipped.source(label)
        for name, trial in studies[label]['automatic']['trials'].items():
            record = records[name]
            if 'same_as' in record:
                record = records[record['same_as']]
            assert record['openings'] == [m['opening'] for m in prior['mouths']]
            assert record['component'] == prior['mouths'][0]['component']
            assert len(record['segments']) + 1 == len(trial['metrics']['points_nm'])
        assert len(records['reference']['segments']) == len(
            prior['reference'][clipped.study.CHECKED]['segments_clear']
        )


def test_shortcut_can_stay_inside_and_larger_move_can_block_it():
    profile = check.archive()['profiles']['1_4']
    ref = clipped.study.receipt()
    model = clipped.study.model_for(ref, ref['profiles'][0])
    for kind, indices in [('automatic', [6]), ('fixed', [6, 7])]:
        path = clipped._path(profile[kind]['trials']['ray_0']['metrics'])
        result = check.inward(model, path, 1024)
        assert result['moved'] == indices and result['metrics']['clear']
        assert result['metrics']['projection']['crossings'] == 0
        assert check.inward(model, path, 128)['metrics']['clear'] == (kind == 'fixed')


def test_offline_notebook_verifies_helix_and_interior_shortcut(tmp_path, monkeypatch):
    import json
    import shutil
    from typing import Any

    case = clipped.study.CASE
    for path in (
        case / 'clipped_v1.json.gz',
        case / 'reference_v1.json',
        clipped.study.catalog.PDBS[clipped.study.NAME],
    ):
        shutil.copyfile(path, tmp_path / path.name)
    monkeypatch.chdir(tmp_path)
    nb = json.loads((case / 'inspect_routes.ipynb').read_text())
    scope: dict[str, Any] = {}
    for cell in nb['cells']:
        if cell['cell_type'] == 'code':
            assert cell['execution_count'] and cell['outputs']
            if 'plot' not in cell['metadata'].get('tags', []):
                exec(''.join(cell['source']), scope)
    assert scope['limiting'] == [111, 114, 134]
    assert scope['contacts'] == [6]
    assert scope['affected'] == [True, False]
    assert len(scope['wide']) == 31 and len(scope['inside']) == 8


def test_displayed_interior_shortcut_keeps_both_original_mouths():
    ref = clipped.study.receipt()
    model = clipped.study.model_for(ref, ref['profiles'][0])
    study = check.archive()['profiles']['1_4']
    trial = study['automatic']['trials']['ray_0']
    shifted = check.inward(model, clipped._path(trial['metrics']), 1024)
    topo = clipped.study.catalog.run(clipped.study.NAME, 1.4, backend='python')
    passage = check.passage(
        model, getattr(topo, 'dfnd'), clipped._path(shifted['metrics'])
    )
    assert passage['component'] == 1 and passage['openings'] == [1, 2]
    assert len(passage['segments']) == 7
