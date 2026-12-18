"""Keep mesh support, wall patches and all limiting atom contacts distinct."""

from fractions import Fraction as F

import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.limiting_contacts import _contacts
from devtools.reference_validator.verify.geometry import _squared, point_is_free
from tests.test_feature_face_contacts import _result
from tests.test_feature_opening_areas import _bounds, _overlap
from tests.test_feature_shore_reach import _capture, _parents
from tests.test_limiting_contacts import _axis, _belt, _benchlab, _tip
from tests.test_swept_volume import _three_tilings
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends

_DIMENSION = {'excluded': None, 'isolated': 0, 'curve': 1, 'patch': 2}


def _exact_witnesses(model, row):
    """Check exact ties, signs and simultaneous clearance before rounding."""
    atoms = {a.source_id: a for a in model.atoms}

    def power(point, idx):
        atom = atoms[idx]
        return _squared(point, atom.center) - (atom.radius + model.probe) ** 2

    for region in row['regions'].values():
        for i, hit in region['atoms'].items():
            j = hit['approach_atom_index']
            v = tuple(map(F, hit['approach_nm']))
            assert point_is_free(model, v)
            if hit['limit_nm'] is not None:
                x = tuple(map(F, hit['limit_nm']))
                assert power(x, i) == power(x, j) == 0
                assert min(power(x, k) for k in atoms) == 0
            else:
                a, b = (tuple(map(F, q)) for q in hit['chord_nm'])
                assert power(a, i) == power(a, j) > 0
                assert power(b, i) == power(b, j) < 0
                assert all(
                    min(power(q, k) for k in atoms) == power(q, j) for q in (a, b)
                )


def _position(q):
    return np.asarray(puw.get_value(q, to_unit='nm'))


def _check_locations(topo, row):
    network = topo.dfnd.network
    source = list(network.atom_indices_map)
    xyz, radii = network.atom_coords, network.atom_radii
    probe = topo.dfnd.dfn.query.probe_radius
    for rid, region in row['regions'].items():
        for idx, contact in region['atoms'].items():
            i = source.index(idx)
            x = _position(contact['limiting_center'])
            y = _position(contact['contact_point'])
            distances = np.linalg.norm(xyz - x, axis=1)
            assert np.all(distances >= radii + probe - 1e-12)
            assert distances[i] == pytest.approx(radii[i] + probe, abs=1e-12)
            assert np.linalg.norm(y - xyz[i]) == pytest.approx(radii[i], abs=1e-12)
            assert np.linalg.norm(x - y) == pytest.approx(probe, abs=1e-12)
            assert rid in row['atoms'][idx]['region_ids']
            assert contact['dimension'] == _DIMENSION[contact['kind']]
            v = np.array(list(map(F, contact['approach_nm'])), dtype=float)
            assert np.all(np.linalg.norm(xyz - v, axis=1) >= radii + probe - 1e-12)
            j = source.index(contact['approach_atom_index'])
            assert distances[j] == pytest.approx(radii[j] + probe, abs=1e-12)
            assert (v - x) @ (x - xyz[j]) >= -1e-12
            if contact['limit_nm'] is not None:
                assert contact['chord_nm'] is None
                assert x == pytest.approx(list(map(float, map(F, contact['limit_nm']))))
            else:
                a, b = (
                    np.array(list(map(F, q)), dtype=float) for q in contact['chord_nm']
                )
                assert np.linalg.norm(a - xyz[i]) >= radii[i] + probe - 1e-12
                assert np.linalg.norm(b - xyz[i]) <= radii[i] + probe + 1e-12
                assert np.linalg.norm(np.cross(x - a, b - a)) < 1e-12


def _compare(topo, reference):
    before = topo.to_records()
    for fid in _parents(topo):
        row = topo.get_feature_atom_contacts(fid)
        areas = topo.get_feature_wall_areas(fid)
        for key in (
            'component_id',
            'component_key',
            'feature_id',
            'mesh_key',
            'structure_index',
            'result_key',
            'wall',
            'contact',
        ):
            assert row[key] == areas[key]
        assert row['support_atom_indices'] == sorted(topo[fid].atom_indices)
        assert row['wall_atom_indices'] == sorted(areas['atoms'])
        assert row['contactable_atom_indices'] == [
            i for i, a in row['atoms'].items() if a['kind'] != 'excluded'
        ]
        assert set(row['atoms']) == set(topo.dfnd.network.atom_indices_map)
        assert row['regions'].keys() == areas['regions'].keys()
        for i, atom in row['atoms'].items():
            ref = reference[row['component_id'], i]
            assert atom['kind'] == ref['kind']
            assert atom['dimension'] == _DIMENSION[ref['kind']]
            assert bool(atom['support_region_ids']) == ref['mesh_member']
            assert atom['support_region_ids'] == sorted(
                r for r, part in areas['regions'].items() if i in part['atom_indices']
            )
            assert atom['region_ids'] == sorted(ref['regions'])
            for rid, observed in ref['regions'].items():
                assert row['regions'][rid]['atoms'][i]['kind'] == observed['kind']
            for surface in ('wall', 'contact'):
                bounds = ref[surface + '_area_nm2']
                _overlap(_bounds(atom[surface]), (bounds.lower, bounds.upper))
                if atom['kind'] != 'patch':
                    assert _bounds(atom[surface]) == (0, 0)
        _check_locations(topo, row)
        yield row
    assert topo.to_records() == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_same_support_two_distinct_pocket_walls(backend):
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        _, reference = _benchlab('separated_gates', 1.4)
        topo = _result(1.4, backend=backend)
    rows = list(_compare(topo, reference))
    assert len(rows) == 2
    for row in rows:
        assert row['support_atom_indices'] == list(range(6))
        x = [F(r['witness_nm'][0]) for r in row['regions'].values()]
        expected = [0, 1, 2, 3] if max(x) < 0 else [0, 1, 4, 5]
        assert row['wall_atom_indices'] == row['contactable_atom_indices'] == expected


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'delta,kind', [(-1, 'patch'), (0, 'isolated'), (1, 'excluded')]
)
def test_opposite_tip_can_touch_without_support_or_area(delta, kind, backend):
    model, data = _tip(F(5, 2) + F(delta, 2**24))
    topo = _capture(data, backend)
    (row,) = _compare(topo, _contacts(model, data))
    assert 4 not in row['support_atom_indices']
    _exact_witnesses(model, row)
    assert row['atoms'][4]['kind'] == kind
    if delta == 0:
        (region,) = row['regions'].values()
        tip = region['atoms'][4]
        assert tuple(map(F, tip['limit_nm'])) == _axis(F(15, 4))
        assert tip['approach_atom_index'] != 4
        assert _position(tip['contact_point']) == pytest.approx(
            list(map(float, _axis(-F(1, 2))))
        )


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('delta,kind', [(-1, 'excluded'), (0, 'curve'), (1, 'patch')])
def test_three_tied_atoms_in_a_quarter_circle(delta, kind, backend):
    model, data = _belt(F(4) + F(delta, 8))
    topo = _capture(data, backend)
    (row,) = _compare(topo, _contacts(model, data))
    assert row['atoms'][1]['kind'] == kind
    _exact_witnesses(model, row)
    if not delta:
        assert len(row['atoms'][1]['region_ids']) == 2
        assert (
            1 in row['contactable_atom_indices'] and 1 not in row['wall_atom_indices']
        )
        for part in row['regions'].values():
            assert part['atoms'][1]['approach_atom_index'] in (0, 2)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_same_contact_types_and_area_bounds_across_three_meshes(backend, monkeypatch):
    previous: dict[tuple[int, ...], dict] = {}
    for topo, dry in _three_tilings(backend, monkeypatch):
        cells = topo.dfnd.get_face_contacts()['cells']
        assert sum(c['state'] == 'dry' for c in cells.values()) == dry
        current = {}
        for fid in _parents(topo):
            row = topo.get_feature_atom_contacts(fid)
            _check_locations(topo, row)
            key = tuple(row['wall_atom_indices'])
            assert key not in current
            current[key] = row['atoms']
            if previous:
                for i, atom in current[key].items():
                    ref = previous[key][i]
                    assert atom['kind'] == ref['kind']
                    for what in ('wall', 'contact'):
                        _overlap(_bounds(atom[what]), _bounds(ref[what]))
        assert len(current) == 2
        previous = current


def test_void_with_nonconsecutive_atom_ids_keeps_physical_contacts():
    from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
    from topomt.dfnd.api import _topography_from_dfnd_result

    ids = [28, 3, 12, 7]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], 'nm'),
        puw.quantity([1.0, 1.01, 1.02, 1.03], 'nm'),
        atom_indices=ids,
    )
    query = DFNDQuery(probe_radius=0.65, connectivity_policy='shared_faces')
    raw = network.get_topography(query=query, backend='python', workers=1, min_size=0)
    topo = _topography_from_dfnd_result(None, network, raw)
    (fid,) = _parents(topo)
    row = topo.get_feature_atom_contacts(fid)
    assert row['feature_type'] == 'void'
    assert row['contactable_atom_indices'] == row['wall_atom_indices'] == sorted(ids)
    _check_locations(topo, row)


def test_reject_mouth_or_modified_support():
    topo = _result(1.4)
    with pytest.raises(ValueError):
        topo.get_feature_atom_contacts('MOU-1')
    topo['POC-1'].atom_indices.pop()
    with pytest.raises(ValueError, match='support'):
        topo.get_feature_atom_contacts('POC-1')


def test_invalid_query_and_inconsistent_areas_are_never_read_as_exclusion(monkeypatch):
    from topomt.dfnd import wall_areas

    topo = _result(0.0, name='regular_tetrahedron')
    with pytest.raises(ValueError, match='positive'):
        topo.get_feature_atom_contacts(_parents(topo)[0])
    other = _result(
        1.4,
        name='regular_tetrahedron',
        connectivity_policy='local_capacity',
        dry_adjacency='face',
    )
    with pytest.raises(ValueError, match='shared_faces'):
        other.get_feature_atom_contacts(next(iter(other)))
    topo = _result(1.4)
    original = wall_areas._partition_walls

    def remove_walls(*args):
        return {rid: {} for rid in original(*args)}

    monkeypatch.setattr(wall_areas, '_partition_walls', remove_walls)
    with pytest.raises(ArithmeticError, match='flux'):
        topo.get_feature_atom_contacts('POC-1')


def test_renamed_parent_units_detached_witness_and_optional_credit(monkeypatch):
    from topomt import _ackredit

    topo = _result(1.4)
    topo.rename_feature('POC-1', 'selected')
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = topo.get_feature_atom_contacts('selected')
        _check_locations(topo, row)
    assert row['feature_id'] == 'selected'
    assert row['scientific_attribution']['status'] == 'unavailable'
    assert row['source_attribution'] == topo.dfnd.attribution
    part = next(iter(row['regions'].values()))
    part['witness_nm'].clear()
    row['support_atom_indices'].clear()
    assert topo.get_feature_atom_contacts('selected')['support_atom_indices'] == list(
        range(6)
    )


def test_record_completed_analysis_on_reuse():
    ackredit = pytest.importorskip('ackredit')
    topo = _result(1.4)
    with ackredit.session('atom-contacts'):
        for _ in range(2):
            row = topo.get_feature_atom_contacts('POC-1')
            assert {
                r['context']['method'] for r in tpm.get_attribution(row)['references']
            } == {'component_analysis'}


def test_groove_wall_includes_sites_outside_the_wet_mesh():
    import gzip
    import json
    from hashlib import sha256

    from devtools.benchlab import opening_shape as study
    from tests.test_opening_shape import ARCHIVES

    case = study.GROOVE, 2.2
    blob = study.archive(*case).read_bytes()
    assert sha256(blob).hexdigest() == ARCHIVES[case]
    frozen = json.loads(gzip.decompress(blob))
    _, topo, source = study.receive(*case, 'python')
    assert source == frozen['source']
    row = topo.get_feature_atom_contacts('POC-1')
    saved = frozen['parents']['POC-1']
    assert row['wall_atom_indices'] == sorted(map(int, saved['atoms']))
    assert len(row['wall_atom_indices']) == 40
    remote = set(row['wall_atom_indices']) - set(row['support_atom_indices'])
    assert len(remote) == 22
    for i in row['wall_atom_indices']:
        _overlap(
            _bounds(row['atoms'][i]['wall']), tuple(map(F, saved['atoms'][str(i)]))
        )
    _check_locations(topo, row)
