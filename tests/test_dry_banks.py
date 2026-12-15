"""Dry-bank checks against exact boxes and the frozen lattice profiles."""

from fractions import Fraction as F
from itertools import permutations

import pytest

from devtools.benchlab import dry_banks as study
from devtools.benchlab import lattice_banks as pair
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.shape_study import agree as agree_shape
from devtools.reference_validator.model import Atom, Model, Tetrahedron, point
from devtools.reference_validator.verify._interval import _Interval
from topomt.dfnd import available_dfnd_backends


def _box(lengths):
    # Six tetrahedra sharing the long diagonal, one for each order of axes.
    result = []
    for order in permutations(range(3)):
        p = [F(0)] * 3
        vertices = [point(p)]
        for k in order:
            p[k] = F(lengths[k])
            vertices.append(point(p))
        result.append(Tetrahedron(tuple(vertices)))
    return result


@pytest.mark.parametrize('lengths', [(1, 1, 1), (4, '1/2', '1/2'), (2, 2, '1/4')])
def test_equal_volumes_distinguish_box_spreads_and_axis_ties(lengths):
    boxes = _box(lengths)
    row = study._dimensions(boxes, F('1/4'))
    assert F(row['volume_nm3']) == 1
    assert study._dimensions(list(reversed(boxes)), F('1/4')) == row
    for i, length in enumerate(lengths):
        lo, hi = map(F, row['diameters'][i])
        assert lo <= 2 * F(length) <= hi
        assert hi - lo <= F(1, 10**9)
        assert (row['shape']['axes'][i] is None) == (lengths.count(length) > 1)


def test_coverage_can_require_an_atom_outside_the_four_centers():
    tet = _box((1, 1, 1))[0]
    atoms = tuple(Atom(i, p, F('0.01')) for i, p in enumerate(tet.vertices))
    blocker = Atom(4, point([F('0.5')] * 3), F(1))
    model = Model((*atoms, blocker), F('0.1'), tet, '0' * 64)
    assert study._cover(model, [tet]) == [[4]]
    with pytest.raises(ValueError, match='coverage'):
        study._verify(model, [tet], [[0]])
    with pytest.raises(ValueError, match='coverage'):
        study._verify(model, [tet], [[4, 4]])
    with pytest.raises(ArithmeticError, match='budget'):
        study._cover(model, [tet], budget=0)


def test_proportions_require_a_positive_probe_and_dry_volume():
    with pytest.raises(ValueError, match='positive'):
        study._dimensions([], F('0.1'))
    with pytest.raises(ValueError, match='positive'):
        study._dimensions(_box((1, 1, 1)), F(0))


def test_multiple_ball_cover_requires_both_children():
    tet = _box((1, 1, 1))[0]
    atoms = tuple(Atom(i, p, F('0.8')) for i, p in enumerate(tet.vertices))
    model = Model(atoms, F('0.1'), tet, '0' * 64)
    proofs = study._cover(model, [tet])
    assert proofs[0][0] is None
    study._verify(model, [tet], proofs)
    with pytest.raises(ValueError, match='Incomplete'):
        study._verify(model, [tet], [proofs[0][:-1]])


def test_displaced_boundary_accounts_for_dry_and_hull_neighbors():
    from devtools.benchlab.lattice_exposure import DISPLACED, receive

    _, data, source = receive(DISPLACED, 0.4, 'python')
    banks, faces = study._supports(data)
    assert sorted(map(len, banks.values())) == [1, 3]
    assert len(faces['hull']) == 12
    assert sum(len(faces[key]) for key in banks) == 7
    assert sum(map(len, faces.values())) == source['carrier_faces']


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', [pair.REGULAR, pair.DISPLACED])
def test_banks_and_directly_exposed_volume(case, backend):
    saved = pair._read(
        pair.ARCHIVE, '57d7f0b685643a467eccffc07627c81a2bc9fb06868d2b9496af200b0b18f01a'
    )
    assert saved['protocol'] == pair.PROTOCOL
    assert {'dfnd', 'geometry', 'component_analysis', 'numpy'} <= {
        ref['context']['method']
        for ref in saved['scientific_attribution']['references']
    }
    small, large = rows = pair._compare(case, backend)
    assert len(small['banks']) == (0 if case == pair.REGULAR else 2)
    if small['banks']:
        assert all(
            rank == 1
            for bank in small['banks'].values()
            for rank in bank['nominal_rank']
        )
        assert {b['at_large_probe'] for b in small['banks'].values()} == {'DRY-1'}
        assert (
            sum(
                _Interval(*map(F, b['probe_volumes'])).upper
                for b in small['banks'].values()
            )
            < 1
        )
    for row, original in zip(rows, saved['cases'][case], strict=True):
        assert sum(map(len, row['boundary'].values())) == row['wall_faces']
        assert F(row['dry_nm3']) < F(row['excluded_nm3'][0])
        assert F(row['direct_nm3']) <= F(row['free_nm3'][0])
        physical = row['obstacle']
        assert (
            physical['closed_groups'] == physical['strict_groups'] == [list(range(61))]
        )
        for new, old in [
            (physical, original['obstacle']),
            *[(b, original['banks'][key]) for key, b in row['banks'].items()],
        ]:
            # The candidate numerical eigenvectors can vary between platforms.
            agree_shape([new.pop('shape'), old.pop('shape')])
            for a, b in zip(new.pop('diameters'), old.pop('diameters'), strict=True):
                assert agree(_Interval(*map(F, a)), _Interval(*map(F, b)))
        assert row == original
    assert F(small['dry_nm3']) < F(large['dry_nm3'])


def test_excluded_overlap_counts_tangency_only_for_closed_balls():
    atoms = tuple(
        Atom(i, point([x, 0, 0]), F('0.25'))
        for i, x in enumerate(map(F, ('0', '0.5', '1.5', '3')))
    )
    assert study._groups(atoms, F('0.25'), closed=True) == [[0, 1, 2], [3]]
    assert study._groups(atoms, F('0.25'), closed=False) == [[0, 1], [2], [3]]


def test_volume_moments_of_the_full_cube():
    m = study._moments(_box((1, 1, 1)))
    assert m == [
        F(1),
        *([F(1, 2)] * 3),
        F(1, 3),
        F(1, 4),
        F(1, 4),
        F(1, 3),
        F(1, 4),
        F(1, 3),
    ]
