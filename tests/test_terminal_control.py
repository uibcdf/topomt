import gzip
import json
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256

import pytest

from devtools.benchlab import terminal_control as control
from devtools.benchlab.chamber_boundary_sections import section_fits
from devtools.benchlab.multiarm_chamber import CASE, _plane, reserve
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.probe_radius_tree import probe_radius_tree
from devtools.benchlab.span_history import RADII, _observe_on
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw


def test_only_the_four_north_terminal_atoms_shrink():
    base = reserve(tighter_north=True)
    variant = control.edited_model()
    assert base.domain == variant.domain
    assert base.probe == variant.probe
    changed = set()
    for a, b in zip(base.atoms, variant.atoms, strict=True):
        assert (a.source_id, a.center) == (b.source_id, b.center)
        if a.radius != b.radius:
            x, y, z = b.center
            assert y == Fraction(3, 4)
            assert {abs(x), abs(z)} == {0, Fraction(1, 4)}
            assert a.radius == Fraction(1, 8)
            assert b.radius == Fraction(7, 64)
            changed.add(a.source_id)
    assert changed == {115, 117, 118, 120}


def test_tree_comparison_ignores_ids_but_preserves_unmarked_branches_and_openings():
    def tree(a, b, c, *, openings=1):
        return [
            [
                dict(id=a, labels=['center'], parent=c, openings=0),
                dict(id=b, labels=[], parent=c, openings=openings),
            ],
            [dict(id=c, labels=['center'], parent=None, openings=1)],
        ]

    left = tree(1, 2, 1)
    right = tree(9, 4, 8, openings=0)
    right[0].reverse()
    assert control.signature(left) == control.signature(right)
    assert control.signature(left, mouths=True) != control.signature(right, mouths=True)
    right[0].pop(0)
    assert control.signature(left) != control.signature(right)
    right[0][0]['parent'] = None
    with pytest.raises(ValueError, match='parent'):
        control.signature(right)


def test_terminal_experiment_checks_the_registered_pair():
    def read(name):
        with gzip.open(CASE / name, 'rt') as stream:
            return json.load(stream)

    path = CASE / 'terminal_trees_v1.json.gz'
    pair = read(path.name)
    proof = read('terminal_reference_v1.json.gz')
    assert proof['trees_sha256'] == sha256(path.read_bytes()).hexdigest()
    assert pair['protocol_sha256'] == control.PROTOCOL
    assert pair['edited']['history']['radii_nm'] == list(RADII)
    assert (
        pair['edited']['history']['supports_nm']
        == read('span_history_v1.json.gz')['supports_nm']
    )
    assert set(proof['edited']) == {'29/256', '127/1024', '65/512', '135/1024'}
    assert set(proof['original']) == {'65/512'}
    assert all(
        c['native_agrees']
        for variant in ('original', 'edited')
        for c in proof[variant].values()
    )
    assert set(proof['additional']) == {'original', 'edited'}
    assert all(row['native_agrees'] for row in proof['additional'].values())
    assert len(proof['additional']['original']['region_map']) == 2
    assert len(proof['additional']['edited']['region_map']) == 3
    assert not pair['same_interior'] and not pair['same_with_openings']
    left, right = (pair[k]['levels'][1:] for k in ('original', 'edited'))
    assert control.signature(left) == control.signature(right)
    assert control.signature(left, mouths=True) != control.signature(right, mouths=True)
    assert not proof['original']['65/512']['selected_faces_open']['north']
    assert proof['edited']['65/512']['selected_faces_open']['north']
    assert (
        pair['original']['planes_nm']['window'] == pair['edited']['planes_nm']['window']
    )
    assert (
        pair['original']['planes_nm']['internal']
        == pair['edited']['planes_nm']['internal']
    )
    assert Fraction(pair['original']['planes_nm']['terminal'][1]) < Fraction(
        pair['edited']['planes_nm']['terminal'][0]
    )


def test_north_span_still_cannot_join_the_center_before_east():
    model = replace(control.edited_model(), probe=Fraction(135, 1024))
    assert isinstance(model.domain, Box)
    assert segment_is_free(model, point((0, 0, 0)), point((Fraction(3, 8), 0, 0)))
    assert not section_fits(model, _plane(model.domain, 1, Fraction(1, 4)))
    assert section_fits(model, _plane(model.domain, 1, Fraction(3, 4)))


def test_terminal_loss_is_not_unique_to_the_registered_window():
    with gzip.open(CASE / 'terminal_trees_v1.json.gz', 'rt') as archive:
        pair = json.load(archive)
    history = pair['edited']['history']
    cuts = history['cuts']
    for arm, before, after, terminal in (
        ('east', '3/32', '29/256', 'east_3'),
        ('north', '127/1024', '65/512', 'north_2'),
    ):
        row = cuts[after]
        assert history['sequences'][f'{arm}_1']['mouth_loss_nm'] == [before, after]
        assert cuts[before]['center_component'] in cuts[before]['mouth_components'][arm]
        assert row['mouth_components'][arm]
        assert row['center_component'] not in row['mouth_components'][arm]
        assert Fraction(row['spans'][terminal]['totals_nm3']['mouth_only'][0]) > 0
    assert Fraction(cuts['5/32']['spans']['north_2']['totals_nm3']['neither'][0]) > 0
    for variant in ('original', 'edited'):
        levels = pair[variant]['levels']
        reached = [
            next(row['labels'] for row in level if 'center' in row['labels'])
            for level in levels
        ]
        assert reached[2] == ['center', 'east_1']
        assert reached[3] == ['center', 'east_1', 'north_1']
        assert all('north_1' not in labels or 'east_1' in labels for labels in reached)


def test_receiving_check_detects_a_lost_link_or_an_incorrect_face():
    box = Box(point((-1, -1, -1)), point((1, 1, 1)))
    model = Model(
        tuple(Atom(i, p, Fraction(1, 8)) for i, p in enumerate(box.vertices)),
        Fraction(1, 8),
        box,
        '0' * 64,
    )
    history = _observe_on(model, {}, ('1/8', '1/4'), control.PROTOCOL)
    tree = probe_radius_tree(
        native_data(model, backend='python'),
        puw.quantity([0.125, 0.25], 'nm'),
        backend='python',
    )
    cut = history['cuts']['1/8']
    assert control._check_cut(model, cut, tree, 1)['native_agrees']
    wrong = dict(cut, mouth_components={'north': [], 'east': [1]})
    assert not control._check_cut(model, wrong, tree, 1)['native_agrees']
    tree['intervals'][0]['openings']['links'].clear()
    with pytest.raises(ValueError, match='inclusion'):
        control._annotate(history, tree)


def test_every_archived_tree_cut_retains_its_own_attribution_and_inclusion():
    with gzip.open(CASE / 'terminal_trees_v1.json.gz', 'rt') as archive:
        pair = json.load(archive)
    with gzip.open(CASE / 'span_history_v1.json.gz', 'rt') as archive:
        original = json.load(archive)
    for name, history in [
        ('original', original),
        ('edited', pair['edited']['history']),
    ]:
        tree = pair[name]['tree']
        assert control._annotate(history, tree) == pair[name]['levels']
        for level in tree['levels']:
            credit = level['scientific_attribution']
            assert credit['producer']['name'] == 'TopoMT'
            assert credit['references']
