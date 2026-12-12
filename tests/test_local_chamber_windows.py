import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from devtools.benchlab.local_chamber_windows import CASE, _undominated
from devtools.benchlab.multiarm_chamber import _config, reserve, wide_window_model
from devtools.benchlab.window_partition import _chamber_cut
from devtools.reference_validator.model import Box


def test_overlapping_strength_intervals_do_not_choose_a_window():
    candidates: list[tuple[int, ...]] = [(0,), (1,), (2,)]
    evidence = [[(F(2, 5), F(3, 5)), (F(1, 2), F(4, 5)), (F(0), F(1, 5))]]
    assert _undominated(candidates, evidence) == [(0,), (1,)]


def test_cut_checks_exterior_bypass_between_mouths():
    graph: dict = {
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


def test_which_spans_can_belong_to_the_same_four_arm_chamber():
    """Replay the four alternatives before consulting the construction labels."""
    core = F(1, 4)
    extended = F(1, 2)
    options = {(core, core), (core, extended), (extended, core), (extended, extended)}
    directions = {'east': (0, 1), 'north': (1, 1), 'west': (0, -1), 'south': (1, -1)}
    survivors: dict[str, set[tuple[F, F]]] = {}
    for variant in ('wide', 'tight'):
        case = _archive(CASE / f'local_{variant}_v1.json.gz')
        assert case['model_sha256'] == reserve(tighter_north=variant == 'tight').digest
        graph = case['partition']
        graph['hull_faces'] = {int(i): v for i, v in graph['hull_faces'].items()}
        x, y, z = [list(map(F, a)) for a in graph['axes_nm']]
        interiors = set()
        for east, north in options:
            bounds = [
                (x.index(-core), x.index(east)),
                (y.index(-core), y.index(north)),
                (0, len(z) - 1),
            ]
            cut = _chamber_cut(graph, bounds, directions)
            assert cut['valid'] and len(cut['attachments']) == 4
            interiors.add(tuple(cut['interior']))
        assert len(interiors) == 4
        survivors[variant] = set()
        for choice in case['qualified']:
            pos = {
                a: F(case['candidates'][a][i]['station_nm'])
                for a, i in zip(case['arm_order'], choice, strict=True)
            }
            assert pos['west'] == pos['south'] == core
            survivors[variant].add((pos['east'], pos['north']))
    assert survivors['tight'] == options
    assert survivors['wide'] == {(core, extended), (extended, extended)}

    # The new north window was the parent's hull plane. Its label stays
    # fixed while two internal atoms change radius.
    windows = _config()['window_locations_nm']
    assert (F(windows['east']), F(windows['north'])) == (core, extended)
    parent = wide_window_model().domain
    assert isinstance(parent, Box) and parent.upper[1] == extended
    wide, tight = reserve(), reserve(tighter_north=True)
    assert isinstance(wide.domain, Box)
    assert wide.domain == tight.domain and wide.domain.upper[1] == F(3, 4)
    edits = []
    for a, b in zip(wide.atoms, tight.atoms, strict=True):
        assert a.center == b.center and a.source_id == b.source_id
        if a.radius != b.radius:
            assert (a.radius, b.radius) == (F(1, 16), F(3, 32))
            edits.append(a.center)
    assert set(edits) == {(0, core, -core), (0, core, core)}
