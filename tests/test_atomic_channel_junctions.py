"""Check junction extent on authored geometries independent of the estimator."""

import pytest

from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.graph_arms_study import _graph


@pytest.mark.parametrize(
    'edges, expected',
    [
        ([(0, 1), (0, 2), (0, 3), (0, 4)], [[0]]),
        ([(0, 1), (0, 2), (0, 5), (5, 6), (6, 3), (6, 4)], [[0], [6]]),
    ],
)
def test_triplet_bands_and_reported_corridors_on_known_trees(edges, expected):
    graph, mouths = _graph(edges, [(v, v) for v in (1, 2, 3, 4)])
    result = extent(graph, mouths)
    assert result['first_width'] == 0 and result['cores'] == expected
    for order in result['thinned'].values():
        assert order['zones'] == expected
        assert order['degrees'] == ([4] if len(expected) == 1 else [3, 3])
