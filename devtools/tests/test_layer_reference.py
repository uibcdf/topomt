"""Independent controls for multiple free regions in a single hull."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab import layer_reference as panel
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.power_contracts import PowerLimits
from devtools.reference_validator.verify.power_cells import check


def boxes(probe):
    centers = list(product((-2, 0, 2), (-1, 1), (-1, 1)))
    return Model.from_spheres(
        centers,
        [1] * len(centers),
        probe,
        domain=Box(point((-2, -1, -1)), point((2, 1, 1))),
    )


def test_study_allowance_is_fixed_and_does_not_change_normal_admission():
    assert HullLimits().max_centers == PowerLimits().max_atoms == 256
    for limits in (panel.HULL, panel.POWER):
        for attr in limits.to_record():
            with pytest.raises(ValueError):
                replace(limits, **{attr: getattr(limits, attr) + 1})
    assert panel.POWER.max_support_planes == PowerLimits().max_support_planes
    assert panel.HULL.max_facets == HullLimits().max_facets
    assert panel.POWER.max_atoms == panel.HULL.max_centers == 520


def test_two_closed_cubes_and_free_square_windows_agree_with_ordinary_verifier():
    # Unit half-spacing. Face capacity sqrt(2), cell capacity sqrt(3).
    for probe, counts in [(F(1, 4), [10]), (F(1, 2), [0, 0]), (F(3, 4), [])]:
        model = boxes(probe)
        hull = model.with_center_hull()
        ordinary = check(hull, topology_certificate(hull))
        data = panel.certify(model)
        assert [len(r['openings']) for r in data['regions']] == counts
        assert len(counts) == ordinary['n_components']
        assert sum(counts) == ordinary['n_boundary_patches']
        assert data['cells'] == 12
        if len(counts) == 2:
            assert [list(map(F, r['witness_nm'])) for r in data['regions']] == [
                [-1, 0, 0],
                [1, 0, 0],
            ]
            assert all(len(r['wall_sites']) == 8 for r in data['regions'])


def test_missing_owner_or_changed_free_segment_is_detected(monkeypatch):
    original = panel.propose

    def changed(*args, **kw):
        proof = original(*args, **kw)
        proof['cells'][0]['free_edges'].pop()
        return proof

    monkeypatch.setattr(panel, 'propose', changed)
    with pytest.raises(ValueError, match='whole-edge'):
        panel.certify(boxes(F(1, 4)))
    monkeypatch.setattr(panel, 'propose', original)

    def incomplete(*args, **kw):
        proof = original(*args, **kw)
        proof['cells'].pop()
        return proof

    monkeypatch.setattr(panel, 'propose', incomplete)
    with pytest.raises(ValueError, match='inventory'):
        panel.certify(boxes(F(1, 4)))


def test_large_panel_rejects_foreign_models(tmp_path):
    model = boxes(F(1, 4))
    with pytest.raises(ValueError, match='uniform'):
        panel.certify(
            replace(
                model, atoms=(replace(model.atoms[0], radius=F(2)), *model.atoms[1:])
            )
        )
    with pytest.raises(ValueError, match='case'):
        panel.source('unknown')
    with pytest.raises(ValueError, match='digest'):
        (tmp_path / 'onion_shells_3.pdb').write_bytes(b'changed')
        panel.source('onion_shells_3', tmp_path)


def test_exact_positions_distinguish_two_identical_counts_and_boundary_maxima():
    data = panel.certify(
        boxes(F(1, 2)), positions=[(-1, 0, 0), (0, 0, 0), (1, 0, 0), (3, 0, 0)]
    )
    assert [(r['state'], r['region']) for r in data['landmarks']] == [
        ('free', 0),
        ('blocked', None),
        ('free', 1),
        ('outside_domain', None),
    ]
    assert {row['hull'] for row in data['regions']} == {'interior'}
    opened = panel.certify(boxes(F(1, 4)))
    assert all(p['hull'] == 'boundary' for p in opened['regions'][0]['openings'])


def test_sealed_triangular_shell_requires_whole_face_coverage():
    atoms = [
        tuple(sign if j == i else 0 for j in range(3))
        for i in range(3)
        for sign in (-1, 1)
    ]
    box = Box(point((-1, -1, -1)), point((1, 1, 1)))
    model = Model.from_spheres(atoms, [F(1, 2)] * 6, F(1, 3), domain=box)
    hull, bound = panel.separator(model)
    assert len(hull.planes) == 8 and bound == F(2, 3)
    with pytest.raises(ValueError, match='coverage'):
        panel.separator(replace(model, probe=F(1, 4)))


def test_fast_hull_proposal_cannot_omit_a_facet_or_interior_owner(monkeypatch):
    from types import SimpleNamespace

    model = Model.from_spheres(
        [(0, 0, 0), (4, 0, 0), (0, 4, 0), (0, 0, 4), (1, 1, 1)],
        [1] * 5,
        0,
        domain=Box(point((0, 0, 0)), point((4, 4, 4))),
    )
    assert panel.triangular_hull(model).digest == model.with_center_hull().digest
    monkeypatch.setattr(
        panel,
        'ConvexHull',
        lambda *a: SimpleNamespace(
            simplices=[(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 4)]
        ),
    )
    with pytest.raises(ValueError):
        panel.triangular_hull(model)


def test_full_power_constraint_order_is_identical_for_integer_and_rational_sources():
    from devtools.benchlab.shell_proposal import uniform_planes
    from devtools.reference_validator.power_contracts import proposed_planes

    for model in (boxes(F(1, 4)), panel.source('packed_blob_dense')):
        all_planes = uniform_planes(model)
        for atom in model.atoms[::37]:
            assert all_planes(atom) == proposed_planes(model, atom)


def test_larger_probe_assigns_both_sealed_cubes_to_the_same_open_parent():
    deep = panel.certify(boxes(F(1, 2)))
    cut = panel.certify(boxes(F(1, 4)), successors=deep['regions'])
    assert cut['next_owners'] == [0, 0]
    with pytest.raises(ValueError, match='successor'):
        panel.certify(boxes(F(3, 4)), successors=deep['regions'])
