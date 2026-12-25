"""Topology of projected interfaces is independent of polygon subdivision."""

from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.local_polygonal_interface import FOOTPRINT_GAP, B, capture
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw


@pytest.mark.parametrize(
    'name,chains,expected,area',
    [
        ('footprint_gap', 'AC', (2, 2, 0), F(1, 4)),
        ('footprint_overlap', 'AC', (1, 1, 0), F(1, 2)),
        ('footprint_point_contact', 'AC', (1, 2, 0), F(5, 8)),
        ('footprint_ring', 'ACDE', (1, 1, 1), F(3, 4)),
    ],
)
def test_registered_union_has_the_expected_components_and_holes(
    name, chains, expected, area
):
    path = FOOTPRINT_GAP.with_name(f'{name}.pdb')
    topo = capture(path, probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    fid = topo.register_projected_interface(
        aid,
        axis='x',
        maximum_gap=puw.quantity(0.25, 'nm'),
        subfootprints=[f'chain_id == "{c}"' for c in (*chains, 'B')],
    )
    patch = topo.get_interface_realization(fid).patch
    topology = patch.get_footprint_topology()
    assert patch.area_nm2 == area
    assert (
        len(topology.closed_components),
        len(topology.area_components),
        topology.hole_count,
    ) == expected
    assert sorted(i for group in topology.closed_components for i in group) == list(
        range(len(patch.polygons_nm))
    )
    assert (
        _restore(topo).get_feature_interface_patch(fid).get_footprint_topology()
        == topology
    )


def test_ring_rejection_preserves_projection_and_convex_envelope_has_no_hole():
    topo = capture(FOOTPRINT_GAP.with_name('footprint_ring.pdb'), probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    excluded = topo.evaluate_projected_interface(
        aid,
        axis='x',
        maximum_gap=puw.quantity(0.125, 'nm'),
        subfootprints=tuple(f'chain_id == "{c}"' for c in 'ACDEB'),
    )
    assert excluded.status == 'gap_excluded' and excluded.support is None
    assert excluded.get_footprint_topology().hole_count == 1
    convex = topo.evaluate_projected_interface(
        aid, axis='x', maximum_gap=puw.quantity(0.25, 'nm')
    )
    assert convex.area_nm2 == F(1) and convex.get_footprint_topology().hole_count == 0


def test_footprint_topology_reports_the_completed_component_analysis():
    ackredit = pytest.importorskip('ackredit')
    topo = capture(FOOTPRINT_GAP, probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    patch = topo.evaluate_projected_interface(
        aid, axis='x', maximum_gap=puw.quantity(0.25, 'nm')
    )
    with ackredit.session('projected-footprint-topology'):
        shape = patch.get_footprint_topology()
    assert {
        r['context']['method'] for r in tpm.get_attribution(shape)['references']
    } == {'component_analysis'}
