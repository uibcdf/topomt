"""Signed moment conservation, original DFN identities and independent controls."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab import local_moments as study
from devtools.benchlab import moment_bounds as bounds
from devtools.benchlab import regional_moments as regional
from devtools.reference_validator.model import Box, Tetrahedron, point
from devtools.reference_validator.power_contracts import bounding_box
from devtools.reference_validator.verify._interval import _Interval


def test_common_intersection_includes_every_signed_entry():
    rows = [list(bounds.ZERO) for _ in range(3)]
    rows[0][5] = _Interval(F(-1, 10**15), F(0))
    rows[1][5] = _Interval(F(-1, 10**15), F(-1, 10**16))
    with pytest.raises(ArithmeticError, match='xy'):
        regional.common(*map(tuple, rows))


def _archive(name):
    folder, digest = {
        'separated_gates': (
            study.transfer.CASE,
            '5138ec706aad3e4de61e40917dfb88eea1453e4100eb547ef2a15e6d0acd6397',
        ),
        'narrow_interval': (
            study.tube.CASE,
            '9413e8158664f2ec8e71d8ba9c4d452d3afc75f54197a210309e32c8996c3259',
        ),
        'throat_first': (
            study.tube.CASE,
            'ea9c494cec78b869d6e5c7f117a37c2237671779d92fd62e47871aafca360e47',
        ),
    }[name]
    data = study._read(folder / f'moments_{name}_v1.json.gz', digest)
    assert data['case'] == name and data['protocol_sha256'] == study.PROTOCOL
    assert data['prior_sha256'] == (
        study.GATES if name == 'separated_gates' else study.THROAT
    )
    assert (
        tuple(data['order']) == bounds.ORDER
        and tuple(data['unit_nm_powers']) == bounds.DEGREES
    )
    assert data['origin_nm'] == [0, 0, 0]
    return data['results']


def test_gate_b_contributes_on_both_sides_before_its_split():
    rows = study.run('separated_gates')['results']
    frozen = _archive('separated_gates')
    for k, count in [('open', 1), ('closed', 2)]:
        row = rows[k]
        assert row == frozen[k]
        central = [i for i, c in row['carriers'].items() if c == [0, 1, 2, 4]]
        assert len(central) == count
        parts = row['sections']
        for label, sign in [('left', -1), ('right', 1)]:
            ids = [i for i in central if F(parts[label]['nodes'][i][0][0]) > 0]
            assert len(ids) == 1
            first = parts[label]['nodes'][ids[0]][1]
            assert all(sign * F(x) > 0 for x in first)
            mixed = parts[label]['nodes'][ids[0]][6]
            assert all(sign * F(x) > 0 for x in mixed)
        assert row['crossing'] == ([0, 3] if k == 'open' else [])
        # Three reflection symmetries force all first and mixed moments to zero.
        for i in (1, 2, 3, 5, 6, 8):
            lo, hi = map(F, parts['whole']['total'][i])
            assert lo <= 0 <= hi
    assert rows['scientific_attribution']['references']


def test_local_repeated_witness_is_rejected():
    model, data = study.gate_inputs()['closed']
    graph = data.dfn.region_graph
    graph['nodes'][0]['witness_nm'] = graph['nodes'][1]['witness_nm']
    with pytest.raises(ValueError, match='witness'):
        regional.measure(model, data)


def test_very_small_wet_node_keeps_its_signed_moments():
    state = study.throat('narrow_interval', 'upper')
    previous = _archive('narrow_interval')['upper']
    assert state['meshes'] == previous['meshes']
    assert state['checks'] == previous['checks']
    changed = state['meshes']['20']
    assert changed['crossing'] == []
    tiny = study._load(changed['sections']['whole']['nodes']['13'])
    assert 0 < tiny[0].lower <= tiny[0].upper < F(3, 10**30)
    assert tiny[1].upper < 0
    for i in (4, 7, 9):
        assert tiny[i].lower > 0
    assert all(v.upper - v.lower < tiny[0].lower for v in tiny)


@pytest.mark.parametrize('name', ['narrow_interval', 'throat_first'])
def test_every_tube_section_matches_the_original_volumes_and_both_meshes(name):
    prior = study._read(study.tube.CASE / 'throat_volumes_v1.json.gz', study.THROAT)[
        'cases'
    ][name]
    archive = _archive(name)
    assert set(archive) == set(study.tube.STATES)
    for stage, state in archive.items():
        rows, checks = state['meshes'], state['checks']
        assert state['scientific_attribution']['references']
        assert state['agreement'] == study._reconcile_meshes(rows, checks)
        assert set(rows) == {'16', '20'}
        for mesh, row in rows.items():
            assert F(row['plane_nm']) == study.tube.PLANE
            assert row['probe_nm'] == prior['probes_nm'][stage]
            assert study.reconcile(row, checks) == row['crossing']
            study._compare_tube(row, prior['meshes'][mesh]['states'][stage])
        for section in state['agreement'].values():
            # The physical tube is invariant under y and z reflections and exchange.
            values = study._load(section)
            for i in (2, 3, 5, 6, 8):
                assert values[i].lower <= 0 <= values[i].upper
            assert max(values[7].lower, values[9].lower) <= min(
                values[7].upper, values[9].upper
            )


def test_swapping_a_mixed_term_cannot_hide_behind_volume_agreement():
    row = _archive('separated_gates')['closed']
    parts = row['sections']['whole']['nodes']
    parts['0'][6], parts['1'][6] = parts['1'][6], parts['0'][6]
    with pytest.raises(ArithmeticError, match='xz'):
        study.reconcile(row, row['checks'])


def _check_carrier(model, row, ids, depth):
    domain = Tetrahedron(tuple(model.atoms[i].center for i in ids))
    clipped = replace(model, domain=domain)
    box = bounding_box(clipped)
    x = F(row['plane_nm'])
    halves = {
        'left': Box(box.lower, point((x, *box.upper[1:]))),
        'right': Box(point((x, *box.lower[1:])), box.upper),
    }
    for side, half in halves.items():
        # This subdivision uses the tetrahedron and every sphere, without
        # the node witnesses, power cells or moments of the other carriers.
        independent = bounds.subdivide(clipped, half, depth=depth)
        assert not independent.truncated and independent.values[0].lower > 0
        bounds.require_width(independent.values, study.COARSE)
        nodes = row['sections'][side]['nodes']
        (piece,) = [
            study._load(nodes[i])
            for i, c in row['carriers'].items()
            if c == ids and F(nodes[i][0][0]) > 0
        ]
        regional.common(piece, independent.values)


def test_independent_boxes_recover_each_half_of_b_and_the_buried_carrier():
    gates = _archive('separated_gates')
    for k, (model, _) in study.gate_inputs().items():
        _check_carrier(model, gates[k], [0, 1, 2, 4], 7)
    for name in ('narrow_interval', 'throat_first'):
        model = study.tube.ref.fixture(name)
        for state in _archive(name).values():
            row = state['meshes']['20']
            _check_carrier(
                replace(model, probe=F(row['probe_nm'])), row, [16, 17, 18, 19], 8
            )
