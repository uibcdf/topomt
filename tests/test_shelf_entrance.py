"""A separating interior portal need not control escape from either side."""

from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import shelf_entrance as study
from devtools.benchlab import surface_shelf_to_core as shelf
from devtools.benchlab.asymmetric_chamber import _read
from devtools.benchlab.corridor_path import measure
from topomt.dfnd.identity import component_key, external_link_key, patch_support_key


def _graph(result_key):
    vertex = ['0', '1', '0']
    comp = component_key(result_key, 'wet', 'region')
    link = external_link_key(comp, patch_support_key([([0, 1, 2], vertex)]))
    return dict(
        components=[dict(component_key=comp, support_key='region')],
        openings=[dict(external_link_key=link, patch_ids=[0])],
        nodes=[dict(id=3)],
        patches=[dict(witness_nm=vertex, atom_indices=[1, 2, 0])],
        seams=[],
    )


def test_compare_wet_support_only_after_checking_both_context_keys():
    first, second = _graph('face'), _graph('positive_area')
    reference = study.wet_support(first, 'face')
    assert first == _graph('face')
    assert reference == study.wet_support(second, 'positive_area')
    second['nodes'][0]['id'] = 4
    assert reference != study.wet_support(second, 'positive_area')
    with pytest.raises(ArithmeticError):
        study.wet_support(first, 'positive_area')
    first['patches'][0]['witness_nm'][1] = '3'
    with pytest.raises(ArithmeticError):
        study.wet_support(first, 'face')


def _cut():
    return dict(
        status='separating',
        selected_portal=9,
        portals={9: dict(part_ids=[2, 4])},
        parts={
            2: dict(side='negative', opening_ids=[7], witness_nm=['-1', '0', '0']),
            4: dict(side='positive', opening_ids=[7], witness_nm=['1', '0', '0']),
        },
        remaining_components=[
            dict(part_ids=[4], opening_ids=[7]),
            dict(part_ids=[2], opening_ids=[7]),
        ],
    )


def test_original_opening_can_occur_on_both_sides_of_one_separating_portal():
    assert study.check_partition(_cut(), F(0), 7) == 9


@pytest.mark.parametrize('pid', [2, 4])
def test_reference_point_may_belong_to_the_boundary_of_a_closed_side(pid):
    cut = _cut()
    cut['parts'][pid]['witness_nm'][0] = '0'
    assert study.check_partition(cut, F(0), 7) == 9


@pytest.mark.parametrize(
    'fault', ['extra', 'repeat', 'owner', 'side', 'station', 'bypass', 'part']
)
def test_shared_aperture_does_not_authorize_extra_or_misassigned_crossings(fault):
    cut = _cut()
    if fault == 'extra':
        cut['portals'][10] = cut['portals'][9]
    elif fault == 'repeat':
        cut['remaining_components'] *= 2
    elif fault == 'owner':
        cut['remaining_components'][0]['opening_ids'] = [8]
    elif fault == 'side':
        cut['parts'][4]['side'] = 'negative'
    elif fault == 'station':
        cut['parts'][4]['witness_nm'][0] = '-1'
    elif fault == 'part':
        cut['portals'][9]['part_ids'] = [2, 2]
    else:
        cut['status'] = 'bypass'
    with pytest.raises(ArithmeticError):
        study.check_partition(cut, F(0), 7)


@pytest.mark.parametrize('case', shelf.CASES)
def test_unrestricted_path_bypasses_only_the_low_band(case):
    points, paths, wall = study.geometry(case, shelf.PROBES[0])
    plane = points['north'][0]
    assert points['left'][0] < plane == points['south'][0] < points['right'][0]
    assert max(points[k][2] for k in ('north', 'south')) <= study.CAP
    assert paths['crossing'][1][2] == paths['crossing'][2][2] > study.CAP
    assert all(p[0] < plane for p in paths['left_exit'])
    assert all(p[0] > plane for p in paths['right_exit'])
    assert ('filled' in points) == (case == 'flat')
    assert (
        wall['status']
        == dict(
            attached='connected',
            detached='separate',
            flat='no_core_on_declared_support',
        )[case]
    )


@pytest.mark.parametrize(
    'case,digest',
    [
        (
            'attached',
            '3e1a818d4d12247cd9b85473b4dfa302801cd73cb90787d8c9e8dc09d29cc015',
        ),
        (
            'detached',
            'bcd758d5e80e1d5beaef8a64d1c54c924abf928e7a535aad428a7799bfeaa2ab',
        ),
        ('flat', 'bc30e4ae09d8691d6b5c5913aa4a2eb4ea365d0c01570b5a76344602cf4fe235'),
    ],
)
def test_same_interior_partition_with_and_without_an_accessible_recess(case, digest):
    original = _read(shelf.CASE / 'shelf_to_core_v1.json.gz', study.SOURCE)
    report = _read(shelf.CASE / f'{case}_entrance_v1.json.gz', digest)
    protocol = (shelf.CASE / 'entrance_protocol.md').read_bytes()
    assert report['protocol_sha256'] == sha256(protocol).hexdigest() == study.PROTOCOL
    assert report['case'] == case and report['source_sha256'] == study.SOURCE
    assert report['backends'] == ['python', 'rust']
    for r, old, row in zip(
        shelf.PROBES, original['cases'][case], report['probes'], strict=True
    ):
        model, _, _ = shelf._fixture(case, r)
        points, paths, wall = study.geometry(case, r)
        assert F(row['probe_nm']) == r
        assert row['model_sha256'] == old['model_sha256'] == model.digest
        assert row['topology_sha256'] == old['topology_certificate_sha256']
        assert row['wall'] == old['wall_reach'] == wall
        a, b = row['graphs']['face'], row['graphs']['positive_area']
        assert old['result_key'] == a['result_key'] != b['result_key']
        assert a['dry_cells'] == b['dry_cells'] == []
        assert (row['family'], row['parent'], row['mouth']) == (
            'pocket',
            'POC-1',
            'MOU-1',
        )
        north, south = row['selected_portals']
        assert north == south
        oid = row['opening']
        assert row['remaining_openings'] == [[oid], [oid]]
        assert row['positions'].keys() == points.keys()
        for name, p in points.items():
            entry = row['positions'][name]
            assert tuple(map(F, entry['xyz_nm'])) == p
            assert entry['hull'] == (
                'boundary' if name.endswith('_exit') else 'interior'
            )
            assert entry['access'] == ('excluded' if name == 'filled' else 'open')
            assert entry['feature_id'] == (None if name == 'filled' else row['parent'])
        for name, path in paths.items():
            route = row['routes'][name]
            proof = measure(model, path)
            assert proof['clear']
            assert route['points_nm'] == proof['points_nm']
            assert route['capacity_nm'] == proof['capacity_nm']
            assert route['endpoint_opening_ids'] == [
                [],
                [] if name == 'crossing' else [oid],
            ]
