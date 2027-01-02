"""Guard original MOLE outcomes and the saved-input contract."""

import json
import xml.etree.ElementTree as ET
from hashlib import sha256

import pytest

from devtools.benchlab import lysozyme_mole as study


def test_an_empty_completed_search_preserves_origin_and_nearest_end_information():
    payload = dict(
        Version=study.VERSION,
        FoundOrigin=False,
        Channels={'Paths': [], 'Tunnels': []},
        Origins={'User': {'Points': []}, 'InputOrigins': {'Points': []}},
    )
    stdout = (
        f'WebChemistry Tunnels {study.VERSION}, example\n'
        'Reading structure... 1001 atoms, 129 residues.\n'
        '    => Delta = 0.81ang, Near {survey}\nDone in 1 s.\n'
    )
    outcome = study.original_outcome(json.dumps(payload).encode(), stdout.encode())
    assert outcome['found_origin'] is False
    assert outcome['profiles'] == []
    assert outcome['endpoint_displacements_A'] == [0.81]
    with pytest.raises(ValueError, match='complete'):
        study.original_outcome(json.dumps(payload).encode(), b'Process exited.')


def test_archived_searches_keep_their_original_controls_and_endpoint_scope():
    path = study.STUDY / 'mole_original_v1.zip'
    assert (
        sha256(path.read_bytes()).hexdigest()
        == '2ccd0bb17f1df26d9d990acf39c626096b07dfd6e3666f8ec7b96f0bce66976e'
    )
    original = study.read_original(path)
    for name, depth in [('a-shallow', '1'), ('a-default', '8')]:
        config = ET.fromstring(original[f'{name}/config.xml'])
        assert config.find('Params/Cavity').get('MinDepth') == depth
        assert config.find('Params/Tunnel').get('OriginRadius') == '5.0'
    config = ET.fromstring(original['chord/config.xml'])
    assert config.find('Paths/Path').get('Axis') == '1'
    raw = (study.STUDY / 'mole_comparison_v1.json').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == 'a7422105fef22a9ca597cf33cb3035df0489b02c75083eec4b4fc1c0346dc6c5'
    )
    queries = json.loads(raw)['queries']
    assert not queries['a-default']['found_origin']
    assert queries['network']['endpoint_displacements_A'] == [0.81, 0.95]
    assert queries['network']['profiles'] == []
    (profile,) = queries['a-shallow']['profiles']
    assert profile['original_sample_min_A']['Radius'] == 1.398
    assert profile['common_polyline']['limit_A'] == [1.307671, 1.307672]
    assert profile['connected_polyline']['fit'] == 'overlap'
