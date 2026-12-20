"""Check bracketing and physical filtering independently of public feature counts."""

from fractions import Fraction as F
from itertools import pairwise
from math import inf, nextafter

import pytest

from devtools.benchlab import toroidal_threshold as study
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt.dfnd import available_dfnd_backends


def test_bracket_includes_contact_in_the_blocked_side():
    r = F(1, 4)
    assert study.bracket(r, F(1)) == (nextafter(0.75, -inf), 0.75)
    low, high = study.bracket(r, F(2))
    assert nextafter(low, inf) == high and (r + F(low)) ** 2 < 2 < (r + F(high)) ** 2


def test_blocked_chord_removal_does_not_claim_physical_disconnection():
    graph = {
        'nodes': [
            {'id': i, 'witness_nm': list(map(str, p))}
            for i, p in enumerate([(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0)])
        ],
        'patches': [
            dict(id=i, region_ids=[i, (i + 1) % 4], witness_nm=list(map(str, p)))
            for i, p in enumerate([(1, 1, 0), (-1, 1, 0), (-1, -1, 0), (1, -1, 0)])
        ],
    }
    _, loop = study.filtered(graph, [])
    assert loop is not None
    assert loop[0] == loop[-1] and len(loop) == 9
    assert study.filtered(graph, [[0, -1]])[1] is None


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_native_transition_matches_independent_limiting_atoms(backend):
    from dataclasses import replace

    from devtools.benchlab.asymmetric_chamber import _read

    record = _read(
        study.circuit.CASE / 'threshold_v1.json.gz',
        'c22ac329d8484be49cd068848307d88995a184ecd00702f8261d64dc40dfe4ed',
    )
    assert record['protocol_sha256'] == study.PROTOCOL
    assert (
        record['native_sha256'] == study.NATIVE
        and record['geometry_sha256'] == study.native.GEOMETRY
    )
    source = study.native.geometry()
    _, (model, _) = study.circuit.inputs()
    limit = F(source['bound']['d2_nm2'])
    radii = study.bracket(model.atoms[0].radius, limit)
    curve = study._path(source['selected'])
    start, end = curve[4:6]
    # Segment five spans the constriction. Reverse the rest of the loop
    # to join its two fixed endpoints from the other side.
    detour = curve[4::-1] + curve[-2:4:-1]
    assert detour[0] == start and detour[-1] == end
    origin, target = (study.puw.quantity(list(q), 'nm') for q in (start, end))
    limiting_atoms = tuple(source['selected']['atoms'])
    graphs = []
    crossings = []
    cut_crossings = None
    for index, (probe, saved) in enumerate(zip(radii, record['profiles'], strict=True)):
        assert F(saved['probe_nm']) == F(probe)
        actual = replace(model, probe=F(probe))
        assert all(point_is_free(actual, q) for q in (start, end))
        assert segment_is_free(actual, start, end) == (index == 0)
        assert all(segment_is_free(actual, p, q) for p, q in pairwise(detour))
        topo = study.tpm.get_topography(
            str(study.catalog.PDBS[study.circuit.NAME]),
            method='dfnd',
            connectivity_policy='shared_faces',
            backend=backend,
            workers=1,
            min_size=0,
            probe_radius=study.puw.quantity(probe, 'nm'),
        )
        data = getattr(topo, 'dfnd')
        graph = data.dfn.region_graph
        study.native.receiving.route._check_model(data, actual)
        assert (
            study.native.search(study.paths.Sites(actual), graph)['windings']
            == saved['search']['windings']
            == ([1] if index == 0 else [])
        )
        assert (
            study.catalog._check_public(topo, graph) == saved['public'] == {'void': 1}
        )
        passage = topo.get_point_passage(origin, target, backend=backend)
        assert passage['status'] == 'connected'
        for side, point in (('start', start), ('end', end)):
            anchor = passage[side]
            assert anchor['position_nm'] == [str(x) for x in point]
            assert anchor['access'] == 'enclosed' and anchor['feature_type'] == 'void'
            assert not anchor['openings']
        assert passage['start']['feature_id'] == passage['end']['feature_id']
        assert passage['route'] is not None
        crossings.append(len(passage['route']['crossings']))
        if index == 0:
            (critical_patch,) = [
                patch['id']
                for patch in graph['patches']
                if tuple(sorted(patch['atom_indices'])) == limiting_atoms
            ]
            assert any(
                critical_patch in step['patch_ids']
                for step in passage['route']['crossings']
            )
            trial = topo.get_point_passage(
                origin, target, blocked_patch_ids=[critical_patch], backend=backend
            )
            assert trial['status'] == 'connected'
            assert trial['original_route'] == passage['route']
            assert trial['route'] is not None
            assert all(
                critical_patch not in step['patch_ids']
                for step in trial['route']['crossings']
            )
            cut_crossings = len(trial['route']['crossings'])
        graphs.append(study._supports(data))
    a, b = graphs
    assert a['cells'] == b['cells'] and not b['patches'] - a['patches']
    assert list((a['patches'] - b['patches']).elements()) == [limiting_atoms]
    assert crossings == [3, 43] and cut_crossings == crossings[1]
    assert record['removed'] == dict(cells=[], patches=[[195, 196, 226]])
    assert record['proposal']['selected']['clear']


def test_downloaded_circuit_checks(tmp_path, monkeypatch):
    import json
    import shutil
    from typing import Any

    case = study.circuit.CASE
    for p in (
        case / 'circuit_v1.json.gz',
        case / 'threshold_v1.json.gz',
        case / 'reference_v1.json',
        study.catalog.PDBS[study.circuit.NAME],
    ):
        shutil.copyfile(p, tmp_path / p.name)
    monkeypatch.chdir(tmp_path)
    scope: dict[str, Any] = {}
    book = json.loads((case / 'inspect_circuit.ipynb').read_text())
    for cell in book['cells']:
        if cell['cell_type'] == 'code':
            assert cell['outputs'] and cell['execution_count']
            if 'plot' not in cell['metadata'].get('tags', []):
                exec(''.join(cell['source']), scope)
    assert scope['critical'] == [195, 196, 226]
    assert scope['accepted'] == [True, False]
    assert scope['tiles'] == [4, 19]
