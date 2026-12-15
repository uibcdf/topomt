"""Check bracketing and physical filtering independently of public feature counts."""

from fractions import Fraction as F
from math import inf, nextafter

from devtools.benchlab import toroidal_threshold as study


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


def test_native_transition_matches_independent_limiting_atoms():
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
    graphs = []
    for probe, saved in zip(radii, record['profiles'], strict=True):
        assert F(saved['probe_nm']) == F(probe)
        actual = replace(model, probe=F(probe))
        topo = study.tpm.get_topography(
            str(study.catalog.PDBS[study.circuit.NAME]),
            method='dfnd',
            connectivity_policy='shared_faces',
            backend='python',
            workers=1,
            min_size=0,
            probe_radius=study.puw.quantity(probe, 'nm'),
        )
        data = getattr(topo, 'dfnd')
        study.native.receiving.route._check_model(data, actual)
        assert (
            study.native.search(study.paths.Sites(actual), data.dfn.region_graph)[
                'windings'
            ]
            == saved['search']['windings']
        )
        assert (
            study.catalog._check_public(topo, data.dfn.region_graph)
            == saved['public']
            == {'void': 1}
        )
        graphs.append(study._supports(data))
    a, b = graphs
    assert a['cells'] == b['cells'] and not b['patches'] - a['patches']
    assert list((a['patches'] - b['patches']).elements()) == [
        tuple(source['selected']['atoms'])
    ]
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
