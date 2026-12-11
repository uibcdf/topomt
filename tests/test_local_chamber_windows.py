import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.local_chamber_windows import CASE, _undominated
from devtools.benchlab.window_partition import _chamber_cut


def test_overlapping_strength_intervals_do_not_choose_a_window():
    candidates = [(0,), (1,), (2,)]
    evidence = [[(F(2, 5), F(3, 5)), (F(1, 2), F(4, 5)), (F(0), F(1, 5))]]
    assert _undominated(candidates, evidence) == [(0,), (1,)]


def test_cut_checks_exterior_bypass_between_mouths():
    graph = {
        'nodes': [{'cell': cell} for cell in ((1, 1, 0), (0, 1, 0), (2, 1, 0))],
        'edges': [(0, 1, 0, 1), (0, 2, 0, 2)],
        'anchors': {'center': 0, 'west_mouth': 1, 'east_mouth': 2},
        'hull_faces': {1: [(0, -1)], 2: [(0, 1)]},
    }
    bounds = [(1, 2), (0, 2), (0, 1)]
    directions = {'west': (0, -1), 'east': (0, 1)}
    assert _chamber_cut(graph, bounds, directions)['valid']
    graph['hull_faces'][0] = [(2, 1)]
    assert not _chamber_cut(graph, bounds, directions)['valid']
    del graph['hull_faces'][0]
    graph['edges'].append((1, 2, 1, 1))
    assert not _chamber_cut(graph, bounds, directions)['valid']


def _archive(path: Path) -> dict:
    with gzip.open(path, 'rt') as stream:
        return json.load(stream)


def test_archived_local_ranking_keeps_the_correct_tight_cut_but_prefers_the_inner_neck():
    scores = _archive(CASE / 'local_window_scores_v1.json.gz')
    for variant, qualified, preferred in [('wide', 2, 4), ('tight', 4, 3)]:
        path = CASE / f'local_{variant}_v1.json.gz'
        case = _archive(path)
        row = scores[variant]
        assert row['prediction_sha256'] == sha256(path.read_bytes()).hexdigest()
        assert row['geometrically_valid'] == 12
        assert len(row['qualified_match']) == qualified
        assert 4 in row['qualified_match']
        assert row['preferred_match'] == [preferred]
        assert len(case['partition']['open_components']) == 1
        assert all(
            F(span['volume_nm3'][0]) > 0
            for arm in case['candidates'].values()
            for candidate in arm
            for span in candidate['covered_spans']
        )


def test_transfer_partition_and_independent_cut_preserve_the_two_mouth_attachments():
    transfer = _archive(CASE / 'local_tube_v1.json.gz')
    receipt = _archive(CASE / 'local_window_scores_v1.json.gz')['tube']
    assert receipt['matched']
    assert transfer['station_nm'] == '0'
    assert len(transfer['partition']['open_components']) == 1
    for location in ('after_cut', 'covered_cut_locations'):
        owners = transfer[location]
        assert owners['left'] == owners['west_mouth']
        assert owners['right'] == owners['east_mouth']
        assert owners['left'] != owners['right']
