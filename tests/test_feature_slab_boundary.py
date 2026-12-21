"""Measure the selected wall and its separate dry structural support."""

from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import _snapshot
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import model_at
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _pi
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends


def _quantity(p):
    return puw.quantity(list(p), 'nm')


def _slab(topo, parent, p, n, limits, backend):
    return topo.get_feature_section_access(
        parent.feature_id,
        _quantity(p),
        n,
        include_boundary=True,
        slab_limits=tuple(_quantity(q) for q in limits),
        backend=backend,
    )


def _encloses(measured, expected):
    lo, hi = [F(puw.get_value(q, to_unit='nm**2')) for q in measured['interval']]
    assert lo <= expected.upper and expected.lower <= hi
    assert hi - lo <= F(1, 10**12)


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_clipped_quarter_belts_keep_source_atoms_and_physical_contact_scaling(backend):
    corners = list(product((-2, 2), repeat=3))
    model = Model.from_spheres(
        corners,
        [F(1, 2)] * 8,
        F(1, 2),
        domain=Box(point([-2] * 3), point([2] * 3)),
    ).with_center_hull()
    topo, _, (parent,), _ = _capture(model, backend)
    station = (0, 0, F(3, 2))
    limits = (0, 0, F(7, 5)), (0, 0, F(8, 5))
    result = _slab(topo, parent, station, (0, 0, 1), limits, backend)
    boundary = result['boundary']
    atoms = boundary['wall']['atoms']
    assert atoms.keys() == {i for i, v in enumerate(corners) if v[2] == 2}
    assert boundary['shores'] == {}
    for row in atoms.values():
        _encloses(row['wall'], _pi(64) * _exact(F(1, 10)))
        _encloses(row['contact'], _pi(64) * _exact(F(1, 40)))
        assert row['incident_dry_bank_ids'] == []


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_selected_lattice_lane_keeps_only_its_four_wall_atoms(backend):
    model = model_at(3)
    topo, _, (parent,), _ = _capture(model, backend)
    before = _snapshot(topo)
    result = _slab(
        topo,
        parent,
        (0, F(1, 4), F(1, 4)),
        (1, 0, 0),
        ((F(-3, 16), 0, 0), (F(3, 16), 0, 0)),
        backend,
    )
    assert result['status'] == 'no_hull_access'
    assert len(result['pieces']) == 4
    boundary = result['boundary']
    atoms = boundary['wall']['atoms']
    assert atoms.keys() == {
        a.source_id
        for a in model.atoms
        if a.center[0] == 0
        and a.center[1] in (0, F(1, 2))
        and a.center[2] in (0, F(1, 2))
    }
    for row in atoms.values():
        _encloses(row['wall'], _pi(64) * _exact(F(5, 256)))
    assert _snapshot(topo) == before


def test_boundary_requires_explicit_slab_and_remains_optional():
    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    p = _quantity((0, F(1, 4), F(1, 4)))
    with pytest.raises(ValueError, match='slab'):
        topo.get_feature_section_access(
            parent.feature_id, p, (1, 0, 0), include_boundary=True
        )
    baseline = topo.get_feature_section_access(parent.feature_id, p, (1, 0, 0))
    assert 'boundary' not in baseline


def test_crossing_shores_keep_the_original_banks_and_analysis_credit():
    ackredit = pytest.importorskip('ackredit')
    model, _, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, 'python')
    with ackredit.session('slab boundary'):
        result = _slab(
            topo,
            parent,
            (F('.04'), 0, 0),
            (1, 0, 0),
            ((F('.039'), 0, 0), (F('.050'), 0, 0)),
            'python',
        )
    boundary = result['boundary']
    assert result['status'] == 'no_hull_access'
    assert boundary['dry_adjacency'] == 'face'
    assert len(boundary['shores']) == len(boundary['dry_banks']) == 2
    assert len(boundary['wall']['atoms']) == 8
    captured = {c.component_id: c for c in topo.dfnd.dfn.components.dry}
    for bank_id, bank in boundary['dry_banks'].items():
        assert bank['component_key'] == captured[bank_id].component_key
        assert all(
            boundary['shores'][i]['dry_component_id'] == bank_id
            for i in bank['shore_ids']
        )
    for row in boundary['shores'].values():
        lo, hi = (F(puw.get_value(q, to_unit='nm**2')) for q in row['area']['interval'])
        assert 0 < lo**2 <= F(row['area_squared_nm4']) <= hi**2
    for atom, row in boundary['wall']['atoms'].items():
        assert all(
            atom in captured[bid].atom_indices for bid in row['incident_dry_bank_ids']
        )
    assert result['source_attribution'] == topo.dfnd.attribution
    methods = {
        r['context']['method'] for r in result['scientific_attribution']['references']
    }
    assert 'component_analysis' in methods
