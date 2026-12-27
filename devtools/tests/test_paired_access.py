"""Recover a mapped center in two fresh, uncut views of the same structure."""

from fractions import Fraction as F
from itertools import combinations, product

import molsysmt as msm
import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.paired_access import paired_access
from topomt import pyunitwizard as puw

# Thousandths of a nm. Only the three rim positions move with the gate.
APEX = (0, 0, 320)
RIMS = {
    'wide': [(0, 320, -70), (277, -160, -70), (-277, -160, -70)],
    'narrow': [(0, 305, -70), (264, -153, -70), (-264, -153, -70)],
}
PLUG = (0, 0, -340)
REMOTE = (0, 0, -1200)


def _system(tmp_path, groups, moved=False):
    rows = [
        (chain, i, xyz)
        for chain, xyzs in groups.items()
        for i, xyz in enumerate(xyzs, start=1)
    ]
    origin = np.array([1000, -2000, 3000]) if moved else np.zeros(3)
    if moved:
        rows.reverse()
    lines = []
    for serial, (chain, i, xyz) in enumerate(rows, start=1):
        x, y, z = xyz
        coords = (origin + ([-y, x, z] if moved else xyz)) / 100
        lines.append(
            f'HETATM{serial:5d} C    DUM {chain}{i:4d}    '
            + ''.join(f'{v:8.3f}' for v in coords)
            + '  1.00  0.00           C'
        )
    path = tmp_path / 'source.pdb'
    path.write_text('\n'.join(lines) + '\nEND\n')
    source = msm.convert(str(path), to_form='molsysmt.MolSys', get_missing_bonds=False)
    chains, ids = msm.get(source, element='atom', chain_id=True, group_id=True)
    names = [(str(chain), str(i)) for chain, i in zip(chains, ids, strict=True)]
    assert names == [(chain, str(i)) for chain, i, _ in rows]
    return source, dict(enumerate(names)), puw.quantity(origin / 1000, 'nm')


def _run(tmp_path, gate, *, plug=PLUG, moved=False, probe=1.4, **options):
    groups = {'A': [*RIMS[gate], APEX], 'B': [plug]}
    source, keys, anchor = _system(tmp_path, groups, moved)
    return paired_access(
        source,
        keys,
        receptor='A',
        partners=['B'],
        positions=[anchor],
        probe=puw.quantity(probe, 'angstroms'),
        **options,
    )


def _d2(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b, strict=True))


def _radius2(triangle):
    # For any point, its barycentric mean squared distance to the vertices
    # is at most R_circum**2. Hence some expanded atom covers the point.
    a, b, c = (_d2(x, y) for x, y in combinations(triangle, 2))
    return F(a * b * c, 2 * (a * b + b * c + c * a) - a * a - b * b - c * c)


@pytest.mark.parametrize('gate', RIMS)
@pytest.mark.parametrize('moved', [False, True])
def test_open_or_closed_receptor_with_and_without_partner(tmp_path, gate, moved):
    rim = RIMS[gate]
    assert min(_d2(v, (0, 0, 0)) for v in [*rim, APEX, PLUG]) > F('310.001') ** 2
    for a, b in combinations(rim, 2):
        for tip in [APEX, PLUG]:
            assert _radius2([a, b, tip]) < F('309.999') ** 2
    if gate == 'wide':
        assert min(x * x + y * y for x, y, _ in rim) > F('310.001') ** 2
    else:
        # At z = -20 pm the entire hull section still projects inside
        # the rim. This barrier is reached before B (first touch -30 pm).
        assert _radius2(rim) + 50**2 < F('309.999') ** 2
    pair = _run(tmp_path, gate, moved=moved)
    bare, full = pair['receptor'], pair['assembly']
    assert bare['profile']['mesh_key'] != full['profile']['mesh_key']
    assert bare['profile']['position_nm'] == full['profile']['position_nm']
    assert bare['profile']['hull'] == full['profile']['hull'] == 'interior'
    assert bare['sample']['fit'] == full['sample']['fit'] == 'free'
    assert full['sample']['access'] == 'enclosed' and full['openings'] == {}
    for view in [bare, full]:
        assert all(
            F('169.999') < F(r) * 1000 < F('170.001')
            for _, r in view['atoms_nm'].values()
        )
    assert bare['wall']['A'] == full['wall']['A'] == ('1', '2', '3', '4')
    if gate == 'wide':
        assert full['wall']['B'] == ('1',)
        assert bare['sample']['access'] == 'open'
        assert list(bare['openings'].values()) == [{'A': ('1', '2', '3')}]
        assert pair['contrast'] == 'lost_access'
    else:
        assert 'B' not in full['wall']
        assert bare['sample']['access'] == 'enclosed' and bare['openings'] == {}
        assert pair['contrast'] == 'both_enclosed'


def test_remote_control_local_exclusion_and_smaller_probe(tmp_path):
    remote = _run(tmp_path, 'wide', plug=REMOTE)
    assert remote['contrast'] == 'both_open'
    assert remote['assembly']['openings']
    assert remote['assembly']['wall']['B'] == ('1',)
    assert remote['receptor']['openings'] != remote['assembly']['openings']
    small = _run(tmp_path, 'wide', probe=1.0)
    assert small['contrast'] == 'both_open'
    blocked = _run(tmp_path, 'wide', plug=(0, 0, -280))
    assert blocked['contrast'] == 'unresolved'
    assert blocked['assembly']['sample']['fit'] == 'overlap'
    assert blocked['assembly']['sample']['access'] == 'excluded'
    assert blocked['assembly']['openings'] is None


def test_opposing_walls_exist_only_in_the_joint_view(tmp_path):
    # Free z ray. At +/-30 pm on the x axis the center meets the two
    # opposed carbons. Neither half alone can contain the origin.
    side = [
        (340, 0, 0),
        *((340, y, z) for y, z in product((-180, 180), repeat=2)),
        (120, -180, -345),
        (120, 180, -345),
        (120, -340, 0),
        (120, 340, 0),
    ]
    groups = {'A': side, 'B': [(-x, y, z) for x, y, z in side]}
    source, keys, anchor = _system(tmp_path, groups)
    row = paired_access(
        source,
        keys,
        receptor='A',
        partners=['B'],
        positions=[anchor],
        probe=puw.quantity(1.4, 'angstroms'),
    )
    assert row['contrast'] == 'unresolved'
    assert row['receptor']['profile']['hull'] == 'outside'
    assert row['receptor']['sample']['access'] == 'outside'
    assert row['receptor']['wall'] is None
    assert row['assembly']['sample']['access'] == 'open'
    assert all('1' in row['assembly']['wall'][p] for p in ('A', 'B'))


def test_copies_missing_matches_and_failed_queries(tmp_path, monkeypatch):
    groups = {'A': [*RIMS['wide'], APEX], 'B': [PLUG], 'C': [REMOTE]}
    source, keys, anchor = _system(tmp_path, groups, moved=True)

    def compare(copies, positions):
        return paired_access(
            source,
            keys,
            receptor='A',
            partners=copies,
            positions=positions,
            probe=puw.quantity(1.4, 'angstroms'),
        )

    assert compare(['C'], [anchor])['contrast'] == 'both_open'
    row = compare(['B', 'C'], [anchor])
    assert row['contrast'] == 'lost_access'
    assert row['assembly']['wall']['B'] == ('1',)
    assert 'C' not in row['assembly']['wall']
    actual = tpm.get_topography
    calls = []

    def failed(*args, **kwargs):
        calls.append(kwargs['selection'])
        if len(calls) == 2:
            raise ValueError('deliberate query failure')
        return actual(*args, **kwargs)

    monkeypatch.setattr(tpm, 'get_topography', failed)
    assert compare(['B'], [])['match'] == 'missing'
    assert compare(['B'], [anchor, anchor])['match'] == 'ambiguous'
    with pytest.raises(ValueError, match='copy'):
        compare(['unknown'], [anchor])
    with pytest.raises(ValueError, match='copy'):
        compare(['B', 'B'], [anchor])
    assert not calls
    row = compare(['B'], [anchor])
    assert row['contrast'] == 'unresolved'
    assert row['receptor']['sample']['access'] == 'open'
    assert row['assembly']['failure'] == 'ValueError: deliberate query failure'
    assert row['assembly']['sample'] is None


def test_a_moving_receptor_invalidates_the_paired_comparison(tmp_path, monkeypatch):
    capture = tpm.get_topography

    def inconsistent(source, **kwargs):
        if len(kwargs['selection']) == 5:
            coords = msm.get(source, coordinates=True)
            msm.set(source, coordinates=coords + puw.quantity(0.001, 'nm'))
        return capture(source, **kwargs)

    monkeypatch.setattr(tpm, 'get_topography', inconsistent)
    with pytest.raises(ValueError, match='same receptor'):
        _run(tmp_path, 'wide')


def test_parent_edges_survive_sibling_permutation_and_missing_matches(tmp_path):
    layouts = [
        ('wide', REMOTE),
        ('wide', PLUG),
        ('narrow', REMOTE),
        ('narrow', PLUG),
        ('wide', REMOTE),
    ]
    parents = [-1, 0, 0, 2, 1]

    def edges(order):
        frames = []
        for index in order:
            gate, plug = layouts[index]
            child, mapping, center = _system(
                tmp_path, {'A': [*RIMS[gate], APEX], 'B': [plug]}
            )
            frames.append(child)
        source = frames[0]
        for child in frames[1:]:
            msm.append_structures(source, child, in_place=True)
        pairs = {}
        for frame, index in enumerate(order):
            pair = paired_access(
                source,
                mapping,
                receptor='A',
                partners=['B'],
                positions=[center] if index != 4 else [],
                probe=puw.quantity(1.4, 'angstroms'),
                frame=frame,
            )
            if index != 4:
                for view in ['assembly', 'receptor']:
                    assert pair[view]['profile']['structure_index'] == frame
            pairs[index] = pair['contrast']
        return {
            (parents[i], i): (pairs[parents[i]], pairs[i])
            for i in order
            if parents[i] >= 0
        }

    expected = {
        (0, 1): ('both_open', 'lost_access'),
        (0, 2): ('both_open', 'both_enclosed'),
        (2, 3): ('both_enclosed', 'both_enclosed'),
        (1, 4): ('lost_access', 'unresolved'),
    }
    assert edges([0, 1, 2, 3, 4]) == edges([0, 2, 1, 4, 3]) == expected
