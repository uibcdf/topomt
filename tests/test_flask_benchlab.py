import gzip
import json
from fractions import Fraction
from hashlib import sha256

import pytest

from devtools.benchlab.catalog_reference import uniform_pdb_model
from devtools.benchlab.catalog_topology import ROOT, STUDIES
from devtools.benchlab.flask_necks import PDBS, PROBE, RADIUS, compare_incidence


@pytest.mark.parametrize(('case', 'count'), [('narrow', 94), ('wide', 114)])
def test_registered_flask_fixture_uses_the_original_uniform_argon_model(case, count):
    pdb = ROOT / 'topomt/data/synthetic' / f'flask_neck_{case}.pdb'
    source = uniform_pdb_model(pdb, PDBS[case], Fraction(RADIUS), Fraction(PROBE))
    assert len(source.atoms) == count
    assert source.source_sha256 == PDBS[case]
    assert float(source.probe) == 0.14
    assert {float(a.radius) for a in source.atoms} == {0.188}
    assert source.interpretation == 'received_binary64_nm'


@pytest.mark.parametrize(
    ('case', 'access', 'family', 'mouths'),
    [('narrow', 'enclosed', 'void', 0), ('wide', 'open', 'pocket', 1)],
)
def test_flask_public_chamber_matches_the_independent_access(
    case, access, family, mouths
):
    unit = STUDIES / f'flask_neck_{case}'
    raw = (unit / 'reference_v1.json.gz').read_bytes()
    reference = json.loads(gzip.decompress(raw))
    assert reference['chamber_access'] == access
    assert reference['pdb_sha256'] == PDBS[case]
    if case == 'narrow':
        assert reference['closed_surface']['fully_covered']
        assert not reference['closed_surface']['uncovered_triangles']
    else:
        assert reference['free_axis']['mid_tip']
    native = json.loads(gzip.decompress((unit / 'dfnd_v1.json.gz').read_bytes()))
    assert native['reference_sha256'] == sha256(raw).hexdigest()
    assert native['chamber_agrees'] and native['witnesses_free']
    assert native['native']['midpoint_public_type'] == family
    assert native['native']['midpoint_public_children'] == mouths


@pytest.mark.parametrize(
    ('case', 'components', 'openings'), [('narrow', 6, 5), ('wide', 1, 1)]
)
def test_full_flask_hull_inventory_matches_the_saved_native_graph(
    case, components, openings
):
    unit = STUDIES / f'flask_neck_{case}'
    focused = json.loads(gzip.decompress((unit / 'reference_v1.json.gz').read_bytes()))
    exhaustive = json.loads(
        gzip.decompress((unit / 'full_reference_v1.json.gz').read_bytes())
    )
    native = json.loads(gzip.decompress((unit / 'dfnd_v1.json.gz').read_bytes()))
    physical = exhaustive['physical']
    assert physical['model_sha256'] == focused['model_sha256']
    assert physical['regions'] == components
    assert physical['openings'] == openings
    comparison = compare_incidence(physical, native['native'])
    assert all(comparison['anchor_checks'].values())
    assert comparison['chamber_agrees'] and comparison['incidence_agrees']
