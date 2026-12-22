"""Check exact anchor answers when repeated queries use spatial filters."""

from fractions import Fraction as F
from math import nextafter

import numpy as np

from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.simple_cubic_lattice import model_at
from topomt.dfnd._anchor import _locate_anchor, _TetrahedronBoxes
from topomt.dfnd.region_graph import _probe_atlas


def test_anchor_box_filter_keeps_exact_faces_edges_and_vertices():
    topo, _, _, _ = _capture(model_at(3), 'python')
    data = topo.dfnd
    graph = data.dfn.region_graph
    network = data.network
    atlas = _probe_atlas(network, data.dfn.query.probe_radius, 'python')
    boxes = _TetrahedronBoxes(network.atom_coords, network.tetra_atoms)
    corners = [tuple(map(F, corner)) for corner in network.atom_coords]
    cell = network.tetra_atoms[0]

    def centroid(count):
        return tuple(
            sum(axis) / count for axis in zip(*(corners[i] for i in cell[:count]))
        )

    hull = (F(1, 2), F(1, 4), F(1, 4))
    for point in (
        *(centroid(n) for n in (1, 2, 3, 4)),
        (F(1, 7), F(1, 4), F(1, 5)),
        hull,
        (F(nextafter(float(hull[0]), 1.0)), *hull[1:]),
        (F(nextafter(float(hull[0]), 0.0)), *hull[1:]),
        (F(10**400), *hull[1:]),
    ):
        expected = _locate_anchor(data, graph, point, atlas)
        candidates = boxes.candidates(point)
        if candidates is not None:
            assert set(expected['tetrahedron_ids']).issubset(candidates)
        assert _locate_anchor(data, graph, point, atlas, boxes=boxes) == expected
        assert _locate_anchor(data, graph, point, atlas, binned_fit=True) == expected


def test_binned_fit_keeps_tangency_with_coincident_atoms_and_exact_offsets():
    from topomt.dfnd.core._homogeneous import homogeneous
    from topomt.dfnd.core.probe_regions import ProbeAtlas

    atlas = ProbeAtlas(
        np.array([[-1.0, 0, 0], [-1.0, 0, 0], [5.0, 0, 0]]),
        [F(1, 4), F(3, 8), F(1, 8)],
        F(1, 8),
    )
    delta = F(1, 2**95)
    for x, sign in ((F(-3, 2) - delta, 1), (F(-3, 2), 0), (F(-3, 2) + delta, -1)):
        point = homogeneous((x * atlas.scale, 0, 0))
        assert atlas._fit_power_sign(point) == sign
