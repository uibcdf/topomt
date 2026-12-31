"""Independent tests for the uniform-site shell filtration."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab.shell_reference import Shell, bracket
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify.context import CheckedTopology


@pytest.fixture(scope='module')
def octahedron():
    atoms = tuple(
        Atom(2 * axis + i, point([sign if j == axis else 0 for j in range(3)]), F(1, 2))
        for axis in range(3)
        for i, sign in enumerate((-1, 1))
    )
    return Model(
        atoms, F(0), Box(point((-1,) * 3), point((1,) * 3)), 'a' * 64
    ).with_center_hull()


def test_tied_throats_close_before_the_facet_centers(octahedron):
    shell = Shell(octahedron)
    assert shell.seal2 == F(2, 3)
    assert shell.loss2 == 1
    assert [len(shell.slice(q)[1]) for q in (F(1, 4), F(1, 2), F(2, 3), F(1))] == [
        1,
        8,
        0,
        0,
    ]
    assert [len(shell.slice(q)[0]) for q in (F(1, 4), F(1, 2), F(2, 3), F(1))] == [
        1,
        1,
        1,
        0,
    ]
    assert shell.transitions() == [(F(1, 2), 1, 8), (F(2, 3), 8, 0)]


def test_reuse_matches_independent_fixed_probe_checks(octahedron):
    shell = Shell(octahedron)
    for probe in (F(1, 4), F(2, 5), F(1, 2)):
        target = replace(octahedron, probe=probe)
        checked = CheckedTopology(target, topology_certificate(target)).result
        regions, patches = shell.slice((F(1, 2) + probe) ** 2)
        assert (len(regions), len(patches)) == (
            checked['n_components'],
            checked['n_boundary_patches'],
        )


def test_reject_grid_below_base_or_nonuniform_sites(octahedron):
    with pytest.raises(ValueError, match='uniform'):
        Shell(
            replace(
                octahedron,
                atoms=(
                    replace(octahedron.atoms[0], radius=F(1)),
                    *octahedron.atoms[1:],
                ),
            )
        )
    with pytest.raises(ValueError, match='base'):
        Shell(octahedron).slice(F(1, 8))


def test_strict_bracket_also_when_radius_is_an_exact_decimal():
    for q in (F(1), F(2, 3)):
        lo, hi = bracket(q, F(1, 2))
        assert (F(str(lo)) / 10 + F(1, 2)) ** 2 < q < (F(str(hi)) / 10 + F(1, 2)) ** 2
        assert hi - lo < 0.000003


def test_compact_proposal_matches_original_cells_and_rejects_bad_geometry(octahedron):
    from devtools.benchlab.shell_proposal import propose

    for q in (F(0), F(1, 4), F(1, 2)):
        model = replace(octahedron, probe=q)
        proof = propose(model)
        assert proof == topology_certificate(model)
        proof['cells'][0]['vertices'].pop()
        with pytest.raises(ValueError):
            CheckedTopology(model, proof)


def test_strict_hull_sections_keep_atom_owners_and_patch_lineage(octahedron):
    from devtools.benchlab.shell_reference import sections

    shell = Shell(octahedron)
    cuts = sections(shell, octahedron, [1.0, 2.5, 4.0, 5.0])
    assert [len(r['openings']) for r in cuts] == [1, 8, 0, 0]
    assert cuts[1]['previous_opening_indices'] == [0] * 8
    assert [r['regions'] for r in cuts] == [1, 1, 1, 0]
    assert [r['origin_free'] for r in cuts] == [True, True, True, False]
    assert cuts[1]['wall_sites'] == list(range(6))
    assert cuts[3]['wall_sites'] == []
    with pytest.raises(ValueError, match='increasing'):
        sections(shell, octahedron, [2.5, 1.0])
