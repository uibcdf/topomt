"""Reconstruct every solid incidence and passage in the 21 frozen profiles."""

import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations

import pytest

import topomt as tpm
from devtools.benchlab import wet_feature_baseline as first
from devtools.benchlab import wet_shell_baseline as shells
from devtools.benchlab import wet_wall_baseline as walls
from devtools.benchlab import wet_window_baseline as windows
from devtools.benchlab import wet_y_baseline as fork
from devtools.benchlab.local_exit_reference import CASES
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


def _archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def _molecular(case, radius):
    if case in first.PDB_DIGESTS:
        path = tpm.systems[case][case + '.pdb']
        saved = json.loads(first.ARCHIVE.read_bytes())['profiles']
        source = str(path), 'all', first.reference(path, radius).model
    elif case in shells.OPENINGS:
        return shells.receive(case), _archive(shells.ARCHIVE)[case]
    elif case == fork.CASE:
        saved = _archive(fork.ARCHIVE)['profiles']
        source = str(fork.PDB), 'all', fork.receive(radius)[1]
    else:
        saved = _archive(walls.archive(case))['profiles']
        source = walls.receive(case, radius)
    (row,) = [r for r in saved if r['case'] == case and r['probe']['value'] == radius]
    return source, row


def _project(vertices):
    """Twice the absolute area projected onto each coordinate plane."""
    return tuple(
        abs(
            sum(
                a[i] * b[j] - a[j] * b[i]
                for a, b in zip(vertices, vertices[1:] + vertices[:1])
            )
        )
        for i, j in combinations(range(3), 2)
    )


def _coverage(model, inventory):
    centers = {atom.source_id: atom.center for atom in model.atoms}
    parts = defaultdict(list)
    for piece in inventory['pieces'].values():
        polygon = [tuple(map(F, v)) for v in piece['polygon_nm']]
        for side in piece['sides']:
            parts[side['tetrahedron_id'], tuple(side['atom_indices'])].append(polygon)
    for tid, cell in inventory['cells'].items():
        for face in combinations(cell['atom_indices'], 3):
            pieces = parts.pop((tid, face))
            triangle = [centers[i] for i in face]
            if len(pieces) == 1 and set(pieces[0]) == set(triangle):
                continue
            projected = [_project(p) for p in pieces]
            assert all(any(v) for v in projected)
            assert tuple(map(sum, zip(*projected))) == _project(triangle)
    assert not parts


def _check(topo, model, row):
    data = topo.dfnd
    assert model.digest == row['reference']['model_sha256']
    assert first._native(data) == row['native']
    inventory = data.get_face_contacts()
    assert inventory['result_key'] == row['native']['result_key']
    _coverage(model, inventory)
    graph = data.dfn.region_graph
    assert set(inventory['cells']) == {
        c['tetrahedron_id'] for c in graph['cells'] if c['rule'] != 'flat'
    }
    pieces = inventory['pieces']
    expected = Counter(
        ('patch', p['id']) for p in graph['patches'] if not p.get('seam_ids')
    )
    expected.update(('seam', s['id']) for s in graph['seams'])
    recovered: Counter[tuple[str, int]] = Counter()
    for parent in row['public']:
        if parent['type'] == 'mouth':
            continue
        view = topo.get_feature_face_contacts(parent['id'])
        assert view['mesh_key'] == inventory['mesh_key']
        assert view['region_ids'] == parent['region_ids']
        carriers = {graph['nodes'][i]['tetrahedron_id'] for i in parent['region_ids']}
        assert set(view['pieces']) == {
            idx
            for idx, p in pieces.items()
            if any(s['tetrahedron_id'] in carriers for s in p['sides'])
        }
        for idx, piece in view['pieces'].items():
            full = pieces[idx]
            assert piece['polygon_nm'] == full['polygon_nm']
            assert piece['n_passages'] == len(full['passages'])
            for hit in piece['passages']:
                assert set(hit['region_ids']) <= set(parent['region_ids'])
                assert dict(hit, mouth_id=None) in full['passages']
                if hit['seam_id'] is None:
                    (pid,) = hit['patch_ids']
                    recovered['patch', pid] += 1
                else:
                    recovered['seam', hit['seam_id']] += 1
    assert expected == recovered


@pytest.mark.parametrize(
    'case,radius',
    [(c, r) for c, r, _ in first.PROFILES]
    + [(c, 1.4) for c in shells.OPENINGS]
    + [(fork.CASE, r) for r in fork.OPENINGS]
    + [
        (c, r)
        for c in CASES
        for r in {walls.TUBE: (1.2, 1.4), walls.GROOVE: (1.4, 2.2)}.get(c, (0.4,))
    ],
)
def test_molecular_contacts(case, radius):
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        (system, selection, model), row = _molecular(case, radius)
        for backend in available_dfnd_backends():
            topo, _, _ = first._read_molecular(
                system, selection, radius, backend, model
            )
            _check(topo, model, row)


@pytest.mark.parametrize('state', ['straight', 'offset'])
def test_adapter_contacts(state):
    rows = _archive(windows.archive(state))['profiles']
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        for cut, row in zip(windows.cuts(state), rows, strict=True):
            model = windows.model(state, cut['probe_nm'])
            for backend in available_dfnd_backends():
                topo, _ = windows.query(model, backend)
                windows.check_input(topo.dfnd, model)
                _check(topo, model, row)
