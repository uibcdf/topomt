"""Keep the installed replay independent of an editable and validate dry contacts."""

import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import pytest

from devtools.benchlab.depression_install import check_overlap, verify_files


def test_replay_requires_the_installed_packages_and_the_exact_pdb(tmp_path):
    target = tmp_path / 'installed'
    module = target / 'topomt/__init__.py'
    extension = target / 'topomt_dfnd_rust/_dfn_clip.so'
    pdb = target / 'test.pdb'
    for path in (module, extension, pdb):
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(b'')
    key = sha256(b'').hexdigest()
    verify_files(target, module, extension, pdb, key)
    with pytest.raises(ValueError, match='target'):
        verify_files(target, Path(__file__), extension, pdb, key)
    pdb.write_bytes(b'different')
    with pytest.raises(ValueError, match='PDB'):
        verify_files(target, module, extension, pdb, key)


def test_area_certificate_requires_both_tetrahedra_and_the_exact_area():
    a, b, c, d = [(F(x), F(y), F(0)) for x, y in ((0, 0), (2, 0), (2, 2), (0, 2))]
    above = (a, b, c, (0, 0, 1))
    below = (a, b, d, (1, 1, -1))
    center = (F(1), F(1), F(0))
    check_overlap(above, below, [a, b, center], F(1))
    with pytest.raises(ArithmeticError, match='area'):
        check_overlap(above, below, [a, b, center], F(2))
    with pytest.raises(ArithmeticError, match='common'):
        check_overlap(above, below, [a, b, c], F(4))
    with pytest.raises(ArithmeticError, match='common'):
        check_overlap(above, above, [a, b, center], F(1))
    with pytest.raises(ArithmeticError, match='area'):
        check_overlap(above, below, [a, b, b], F(0))


def test_cross_policy_identity_keeps_everything_except_query_bound_keys():
    from devtools.benchlab.depression_install import geometry_key

    graph = dict(
        nodes=[{'id': 1}],
        patches=[],
        seams=[],
        components=[dict(component_key='face', region_ids=[1])],
        openings=[dict(external_link_key='face', patch_ids=[44])],
    )
    before = geometry_key(graph)
    graph['components'][0]['component_key'] = 'area'
    graph['openings'][0]['external_link_key'] = 'area'
    assert geometry_key(graph) == before
    graph['openings'][0]['patch_ids'] = [11]
    assert geometry_key(graph) != before


def test_packaged_face_graphs_and_area_controls_keep_their_original_support():
    from devtools.benchlab.depression_replay import CASES, read
    from devtools.benchlab.synthetic_inventory import ROOT

    rows = json.loads(
        (ROOT / 'devguide/evidence/depression_install_2026_12_31.json').read_text()
    )
    assert set(rows) == set(CASES)
    extra = {
        'surface_funnel': 1588,
        'surface_groove': 395,
        'surface_cleft': 5265,
        'pathological_pocket_in_pocket': 0,
    }
    for name, row in rows.items():
        source = read(name)
        assert row['packaged_pdb_count'] == 73
        assert row['pdb_sha256'] == source['pdb_sha256']
        assert row['face']['wet_key'] == source['result']['wet_key']
        face = row['face']['dry']
        area = row['positive_area']['dry']
        assert face == source['result']['dry']
        assert area['support_key'] == face['support_key']
        assert area['cells'] == face['cells'] and area['components'] == 1
        assert area['edges'] - face['edges'] == area['additional_pairs'] == extra[name]
    assert rows['pathological_pocket_in_pocket']['nested_cuts_verified']
