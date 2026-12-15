"""Keep the window, tightest layer and registered outlet distinct."""

from fractions import Fraction as F
from typing import Literal

import pytest

from devtools.benchlab import section_roles as study


def test_nested_grids_include_both_ends_without_moving_landmarks():
    grids = study.grids()
    assert set().union(*grids.values()) == set(range(33))
    assert grids['coarse'] == list(range(0, 33, 4))
    assert grids['fine'] == list(range(0, 33, 2))
    for name in ('coarse_shifted', 'fine_shifted'):
        assert grids[name][0] == 0 and grids[name][-1] == 32
        assert not {8, 16, 24}.intersection(grids[name])
    assert study.candidates({0: ['3', '4'], 1: ['4', '5'], 3: ['5', '6']}) == [0, 1]
    with pytest.raises(ValueError):
        study.candidates({})


def test_straight_axis_and_reference_are_required():
    from dataclasses import replace

    m = study.models()['uniform']
    assert study.layer_radius(m, 8) == F(1, 32)
    assert study.layer_radius(m, 9) is None
    with pytest.raises(ValueError):
        study.inspect_model('uniform', replace(m, probe=F(1, 4)))
    row = study.inspect_model('uniform', m)
    assert study.Model.from_record(row['model']).digest == m.digest
    assert row['public']['backend'] == 'python'
    assert row['public']['connectivity_policy'] == 'shared_faces'
    assert row['public']['counts'] == {'channel': 1, 'mouth': 2}
    assert row['public']['east_mouth_id']
    assert len(row['cuts']) == 33
    assert row['minima']['fine']['area'] == [0, 8, 16, 24, 32]
    assert row['minima']['fine']['radius'] == [0, 8, 16, 24, 32]


ARCHIVE = 'f6eabbfcbc71bf84ef845bacc888637c05ca1f34e644031c1b5793d1ba8fc643'


def test_saved_profiles_and_reader(tmp_path, monkeypatch):
    import json
    import shutil
    from typing import Any

    from devtools.benchlab.asymmetric_chamber import _read

    path = study.CASE / 'section_roles_v1.json.gz'
    saved = _read(path, ARCHIVE)
    assert saved['protocol_sha256'] == study.PROTOCOL
    assert saved['grids'] == study.grids()
    assert saved['area_unit'] == 'nm**2' and saved['length_unit'] == 'nm'
    cases = saved['cases']
    study._check_layers(cases)
    for name, m in study.models().items():
        row = cases[name]
        assert (
            study.Model.from_record(row['model']).digest
            == row['model_sha256']
            == m.digest
        )
        assert row['public']['counts'] == {
            'channel': 1,
            'mouth': 2 if name == 'uniform' else 4,
        }
        for i, cut in enumerate(row['cuts']):
            assert cut['normal'] == [1, 0, 0]
            assert F(cut['position_nm'][0]) == i * study.H / 8
            lo, hi = map(F, cut['box_area_nm2'])
            assert sum(F(p['area_nm2'][0]) for p in cut['parts']) <= hi
            assert sum(F(p['area_nm2'][1]) for p in cut['parts']) >= lo
            if i in study.LAYERS:
                assert F(cut['reference_radius_nm']) == study.layer_radius(m, i)
    shutil.copy(path, tmp_path / path.name)
    monkeypatch.chdir(tmp_path)
    scope: dict[str, Any] = {}
    book = json.loads((study.CASE / 'inspect_section_roles.ipynb').read_text())
    for cell in book['cells']:
        if cell['cell_type'] == 'code':
            assert cell['outputs'] and cell['execution_count']
            if 'plot' not in cell['metadata'].get('tags', []):
                exec(''.join(cell['source']), scope)
    assert scope['roles'] == [5, 7.5, 10]
    assert scope['minima']['both']['fine_shifted']['area'] == [23, 25]
    assert scope['minima']['extended']['fine']['area'] == [16, 24, 32]


def test_mixed_families_and_control_arms_keep_wet_and_dry_support_across_backends():
    from devtools.benchlab import catalog_topology
    from devtools.benchlab.frame_preparation import fingerprints
    from topomt.dfnd import available_dfnd_backends

    if 'rust' not in available_dfnd_backends():
        pytest.skip('requires the optional DFND companion')

    backends: tuple[Literal['python'], Literal['rust']] = ('python', 'rust')

    def evidence(topo):
        before = fingerprints(topo)
        profiles = {}
        for fid, f in topo.items():
            if f.feature_type == 'mouth':
                continue
            profile = topo.get_feature_depth_profile(fid)
            profiles[fid] = {
                k: v for k, v in profile.items() if not k.endswith('attribution')
            }
        assert before == fingerprints(topo)
        return before, profiles

    for name, radius in [('two_voids_gap14', 1.4), ('two_voids_gap14', 2.2)]:
        receipt = catalog_topology.read_reference(name)
        (reference,) = [
            row
            for row in receipt['profiles']
            if float(row['probe_angstroms']) == radius
        ]
        pair = []
        for backend in backends:
            topo = catalog_topology.run(name, radius, backend=backend)
            catalog_topology.inspect(topo, receipt, reference)
            pair.append(evidence(topo))
        assert pair[0] == pair[1]
    for model in study.models().values():
        pair = []
        for backend in backends:
            result = study.native_result(model, backend=backend)
            pair.append(evidence(study._topography_from_dfnd_result(None, *result)))
        assert pair[0] == pair[1]
