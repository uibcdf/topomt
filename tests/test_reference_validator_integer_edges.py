"""Differential tests for exact all-atom clearance inside verified cells."""

from collections import Counter
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.reference_validator.model import Box, Model, decode_point, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify import power_cells as reader
from devtools.reference_validator.verify.geometry import segment_is_free
from devtools.reference_validator.verify.polytope import _integer_coordinates


def _clear(model, a, b):
    balls = [
        _integer_coordinates((*atom.center, atom.radius + model.probe))
        for atom in model.atoms
    ]
    return reader._edge_clear(_integer_coordinates(a), _integer_coordinates(b), balls)


def test_whole_edges_match_rational_projection_on_all_thirty_models():
    counts: Counter[str] = Counter()
    box = Box(point((-10, -3, -4)), point((10, 3, 4)))
    for radii in [(4,), (4, 4), (4, 5), (4, 4, 4), (4, 4, 3)]:
        for origin, den in [(F(0), 2**80), (F(1, 3), 3**50)]:
            for inc in (-1, 0, 1):
                positions = {1: [0], 2: [-6, 6], 3: [-6, 6, -6]}[len(radii)]
                coords = [(x + origin, 0, 0) for x in positions]
                m = Model.from_spheres(
                    coords, list(radii), F(1) + F(inc, den), domain=box
                )
                proof = topology_certificate(m)
                reader.check(m, proof)
                for cell in proof['cells']:
                    free = set(cell.get('free_vertices', []))
                    if not free:
                        continue
                    vertices = [decode_point(p) for p in cell['vertices']]
                    for i, j in cell['edges']:
                        if not {i, j} <= free:
                            continue
                        a, b = vertices[i], vertices[j]
                        truth = segment_is_free(m, a, b)
                        assert truth == _clear(m, a, b) == _clear(m, b, a)
                        counts['open' if truth else 'blocked'] += 1
    assert counts == {'open': 478, 'blocked': 242}


@pytest.mark.parametrize('offset', [-1, 0, 1])
def test_nondyadic_tangency_to_a_later_atom_and_zero_length(offset):
    domain = Box(point((-4, -4, -4)), point((4, 4, 4)))
    model = Model.from_spheres(
        [(3, 3, 3), (0, F(1, 3), 0)], [F(1, 7), F(1, 3)], 0, domain=domain
    )
    a = point((-F(1, 11), F(offset, 3**95), 0))
    b = point((F(2, 13), F(offset, 3**95), 0))
    assert _clear(model, a, b) == (offset < 0)
    points = [
        a,
        b,
        point((0, 0, 0)),
        point((0, F(1, 3), 0)),
        point((0, -1, 0)),
        point((2, 0, 0)),
    ]
    for start, end in product(points, repeat=2):
        assert _clear(model, start, end) == segment_is_free(model, start, end)
    # Only the general query can be used without prior domain admission.
    assert not segment_is_free(model, a, point((-5, 0, 0)))


def test_prechecked_edges_route_requires_the_complete_cell_check(monkeypatch):
    model = Model.from_spheres(
        [(0, 0, 0)], [1], 0, domain=Box(point((-2, -2, -2)), point((2, 2, 2)))
    )
    cert = topology_certificate(model)
    calls = []
    edge = reader._edge_clear

    def record(a, b, balls):
        calls.append(1)
        return edge(a, b, balls)

    monkeypatch.setattr(reader, '_edge_clear', record)
    reader.check(model, cert)
    assert len(calls) == 12
    calls.clear()
    cert['cells'][0]['vertices'].pop()
    with pytest.raises(ValueError, match='vertex'):
        reader.check(model, cert)
    assert not calls
