from fractions import Fraction
from itertools import product

import pytest


def test_registered_elbows_move_one_arm_on_the_same_lattice():
    from devtools.benchlab.four_window_elbows import config, model

    cfg = config()
    sites = list(product(range(-4, 5), range(-2, 3), range(-1, 2)))
    h = Fraction(1, 4)
    for state, k in [('near_elbow', 2), ('far_elbow', 3)]:
        source = model(state, cfg['probe_radii_nm'][0])
        holes = {(i, 0, 0) for i in range(-4, k + 1)}
        holes |= {(0, j, 0) for j in range(-2, 3)} | {(k, j, 0) for j in (1, 2)}
        assert [a.source_id for a in source.atoms] == [
            i for i, p in enumerate(sites) if p not in holes
        ]
        for a in source.atoms:
            p = sites[a.source_id]
            assert a.center == tuple(h * v for v in p)
            assert a.radius == (h / 4 if p[:2] == (0, 0) else h / 2)
        assert source.domain.lower == (-1, -2 * h, -h)
        assert source.domain.upper == (1, 2 * h, h)
    with pytest.raises(ValueError, match='Unknown'):
        model('straight', cfg['probe_radii_nm'][0])
