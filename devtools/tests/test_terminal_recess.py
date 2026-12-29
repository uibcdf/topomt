"""Check the terminal recess from the registered geometry through its wet parent."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import terminal_reference as ref
from devtools.benchlab.trench_recess import PITCH as H
from devtools.benchlab.trench_recess import PROBES, fixture
from devtools.reference_validator.model import Box
from devtools.reference_validator.verify.geometry import point_is_free


@pytest.mark.parametrize('probe', PROBES)
def test_terminal_distal_halfspaces_keep_source_indices_and_no_other_exit(probe):
    model = fixture('terminal', probe)
    anchors = ref.positions()
    assert point_is_free(model, anchors['neck']) == (probe < H / 2)
    for name, x in zip(
        ('before', 'neck', 'after'), (F(15, 4), F(4), F(17, 4)), strict=True
    ):
        cut = x * H
        assert anchors[name] == (cut, 0, -H)
        distal = ref.distal_box(model, cut)
        assert isinstance(distal.domain, Box) and isinstance(model.domain, Box)
        assert distal.domain.lower == (cut, -2 * H, -3 * H)
        assert distal.domain.upper == model.domain.upper
        assert distal.atoms == tuple(a for a in model.atoms if a.center[0] >= 4 * H)
        assert point_is_free(distal, anchors['recess'])
        assert all(a.center[2] <= 0 for a in distal.atoms)
    with pytest.raises(ValueError):
        ref.distal_box(model, 3 * H)


def test_wall_support_requires_a_strict_free_vertex_on_the_specified_side():
    # The vertex on the left is exterior to the ball. A plane through the
    # right edge removes only a tangent point on the right-hand subcell.
    from devtools.reference_validator.model import Atom, encode_point, point

    atom = Atom(0, point((0, 0, 0)), H / 2)
    vertices = [point((x, 0, 0)) for x in (-2 * H, 0, H)]
    cell = dict(vertices=list(map(encode_point, vertices)), edges=[[0, 1], [1, 2]])
    assert ref.free_on_side(cell, atom, H / 2, F(0), -1)
    assert not ref.free_on_side(cell, atom, H / 2, F(0), 1)
    assert ref.free_on_side(cell, atom, H / 2, -3 * H / 2, 1)


def test_area_minimum_and_retained_support_despite_closure():
    common = None
    for probe in PROBES:
        saved = ref.read(probe)
        full = saved['full']
        opened = probe < H / 2
        assert (full['regions'], full['openings']) == (1 if opened else 2, 1)
        assert sorted(map(len, full['incidence'].values())) == (
            [1] if opened else [0, 1]
        )
        for name, row in saved['slices'].items():
            cut = F(row['x_nm'])
            assert ref.positions()[name][0] == cut
            assert (
                ref.walls(fixture('terminal', probe), saved['proof'], cut)
                == row['wall_atoms']
            )
            if common is None:
                common = row['wall_atoms']
            assert common == row['wall_atoms']
            course, core = map(set, (common['course'], common['recess']))
            assert len(course) == 61 and len(core) == 32
            assert course & core == {124, 127, 128, 131}
        a, b, c = [ref.area(probe, k) for k in ref.PLANES]
        assert a == c and b.upper - b.lower < F(1, 10**12)
        assert (b.lower > 0) == opened
        if opened:
            assert 0 < b.upper < a.lower
            before, neck, after = [saved['slices'][k]['distal'] for k in ref.PLANES]
            assert F(before['volume_nm3'][0]) > F(neck['volume_nm3'][1])
            assert F(neck['volume_nm3'][0]) > F(after['volume_nm3'][1])
        else:
            assert b.upper == 0 and (a.lower > 0) == (probe == H / 2)
    with pytest.raises(ValueError):
        ref.read(F(0))
