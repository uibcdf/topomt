"""Match native axes and their full opening membership to the checked control."""

import gzip
import json
from hashlib import sha256

import pytest

from devtools.benchlab import square_window_native as study
from devtools.benchlab import square_window_reference as ref
from topomt.dfnd import available_dfnd_backends


def test_recorded_confinement_controls_and_split_ownership():
    raw = (ref.CASE / 'dfnd_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '89796fe21749f54ed5626c6d4e8c391b683c49055298ac65e0212c719aede833'
    )
    recorded = json.loads(gzip.decompress(raw))
    assert recorded['reference_sha256'] == study.REFERENCE
    rows = recorded['profiles']
    assert set(rows) == set(ref.VARIANTS)
    assert sum(r['node_witnesses'] for r in rows.values()) == 250
    assert (
        sum(len(o['patches']) for r in rows.values() for o in r['openings'].values())
        == 100
    )
    assert rows['extension_0']['parent'] == 'percolating'
    assert rows['extension_1']['parent'] == 'channel'
    assert [
        r['max_depth_hops'] for r in (rows['extension_4'], rows['central_gap'])
    ] == [6, 3]
    split = rows['extension_6']
    assert (split['wet_cells'], split['node_witnesses']) == (42, 46)
    assert [
        len(set(cell['region_by_node'].values())) for cell in split['split_cells']
    ] == [3, 3]
    source_profiles = study.reference()['profiles']
    for variant, row in rows.items():
        source = source_profiles[variant]
        assert set(row['openings']) == set(source['physical']['incidence']['REG-1'])
        assert set(recorded['scientific_attribution'][variant]) == {'python', 'rust'}


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('variant', ref.VARIANTS)
def test_square_entrance_native_membership(variant, backend):
    row = study.reference()['profiles'][variant]
    result, credit = study.observe(variant, row, backend)
    assert result['node_witnesses'] > 0
    splits = result['split_cells']
    assert result['node_witnesses'] == result['wet_cells'] + sum(
        len(s['region_by_node']) - 1 for s in splits
    )
    for split in splits:
        groups = list(split['region_by_node'].values())
        assert len(set(groups)) == len(groups) > 1
    assert result['scope'] == 'topological_family'
    # Compare the public outcome independently of local mesh IDs, which
    # can differ when a co-spherical set admits multiple triangulations.
    assert result['parent'] == (
        'percolating' if variant == 'extension_0' else 'channel'
    )
    assert len(result['openings']) == row['physical']['openings']
    assert set(result['openings']) == set(row['physical']['incidence']['REG-1'])
    mouths = [v['mouth'] for v in result['openings'].values()]
    if result['parent'] == 'percolating':
        assert result['wall_faces'] == 0 and all(m is None for m in mouths)
    else:
        assert result['parent'] == 'channel' and result['wall_faces'] > 0
        assert None not in mouths and len(set(mouths)) == len(mouths)
    assert 'dfnd' in {x['context']['method'] for x in credit['references']}


def test_wrong_reference_is_rejected():
    row = study.reference()['profiles']['extension_0']
    with pytest.raises(ValueError, match='model'):
        study.observe('extension_1', row, 'python')
