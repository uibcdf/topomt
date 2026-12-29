"""Exercise the reader's public result and catalogue against the bundled evidence."""

import re
from pathlib import Path
from typing import Any

import pytest

from tests.test_benchlab_public_topography import public_result
from topomt.features import (
    _FEATURE_TYPE_REGISTRY,
    _FEATURE_TYPES_BY_SHAPE_TYPE,
    BaseFeature,
)

ROOT = Path(__file__).resolve().parents[1]
GUIDE = ROOT / 'docs/content/user'


def run_reader_page(name, *, before_heading=None):
    page = GUIDE / name
    text = page.read_text()
    if before_heading is not None:
        text, _, _ = text.partition(f'\n## {before_heading}\n')
    blocks = re.findall(r'^```python\n(.*?)^```$', text, re.M | re.S)
    assert blocks, f'Expected a runnable reader example in {page}'
    namespace: dict[str, Any] = {}
    for block in blocks:
        exec(compile(block, str(page), 'exec'), namespace)
    return namespace


def test_reader_registers_an_interface_on_the_retained_planar_capture(
    tmp_path, monkeypatch
):
    from devtools.benchlab.planar_interface_patch import INPUT

    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('## Register a projected interface', 1)[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    (tmp_path / 'input.pdb').write_bytes(INPUT.read_bytes())
    monkeypatch.chdir(tmp_path)
    namespace: dict[str, Any] = {}
    exec(compile(block, str(page), 'exec'), namespace)
    assert namespace['interface'].feature_type == 'interface'
    assert namespace['support'].kind == 'projected_interface_patch'
    assert str(namespace['patch'].area_nm2) == '1/8'


def test_reader_registers_an_oblique_interface():
    from devtools.benchlab.oblique_interface_patch import oblique_source
    from devtools.benchlab.planar_interface_patch import _capture

    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('### Supply an oblique normal', 1)[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    namespace = dict(oblique_topo=_capture(oblique_source(), 1))
    exec(compile(block, str(page), 'exec'), namespace)
    assert str(namespace['patch'].area_squared_nm4) == '1/32'
    assert str(namespace['patch'].gap_squared_nm2) == '9/32'


def test_reader_recovers_a_local_interface_realization(tmp_path, monkeypatch):
    from devtools.benchlab.local_polygonal_interface import INPUT

    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('### Register a local polygonal interface', 1)[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    (tmp_path / 'input.pdb').write_bytes(INPUT.read_bytes())
    monkeypatch.chdir(tmp_path)
    namespace: dict[str, Any] = {}
    exec(compile(block, str(page), 'exec'), namespace)
    relation = namespace['realization']
    assert relation.kind == 'realizes'
    assert str(relation.patch.area_nm2) == '9/128'


def test_reader_saves_a_local_wet_wall_contact():
    from fractions import Fraction

    from devtools.benchlab.local_wet_wall_contact import _five_site_model, _selection

    groove, groove_id, ids, _ = _selection(
        _five_site_model(Fraction(2), Fraction(5)), [0, 1, 2]
    )
    reached_pairs = [(ids['piece_id'], ids['region_id'])]
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('### Save a local wet-wall contact', 1)[1]
    block = section.split('```python\n', 1)[1].split('```', 1)[0]
    namespace = dict(groove=groove, groove_id=groove_id, reached_pairs=reached_pairs)
    exec(compile(block, str(page), 'exec'), namespace)
    assert namespace['contact'].radius_squared_nm2 > 0


def test_reader_registers_the_folded_roof_relief():
    from devtools.benchlab.bounded_feature_ownership import _capture
    from devtools.benchlab.multisite_dry_relief import _model

    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('## Register a dry relief', 1)[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    namespace = dict(topo=_capture(_model('pair')))
    exec(compile(block, str(page), 'exec'), namespace)
    assert namespace['support'].kind == 'dry_relief_volume'
    assert str(namespace['relief'].volume_nm3) == '5/6'
    assert namespace['relief'].partition.status == 'unresolved'


def test_reader_registers_the_explicit_footprint_union(tmp_path, monkeypatch):
    from devtools.benchlab.local_polygonal_interface import FOOTPRINT_GAP

    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('### Register an explicit union of footprints', 1)[
        1
    ]
    code = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    (tmp_path / FOOTPRINT_GAP.name).write_bytes(FOOTPRINT_GAP.read_bytes())
    monkeypatch.chdir(tmp_path)
    namespace: dict[str, Any] = {}
    exec(compile(code, str(page), 'exec'), namespace)
    patch = namespace['patch']
    assert len(patch.polygons_nm) == 2 and str(patch.area_nm2) == '1/4'


def test_reader_counts_the_projected_ring_hole():
    from devtools.benchlab.local_polygonal_interface import FOOTPRINT_RING, B, capture
    from topomt import pyunitwizard as puw

    topo = capture(FOOTPRINT_RING, probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    ring = topo.evaluate_projected_interface(
        aid,
        axis='x',
        maximum_gap=puw.quantity(0.25, 'nm'),
        subfootprints=[f'chain_id == "{c}"' for c in 'ACDEB'],
    )
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split(
        '### Read the topology of a projected footprint', 1
    )[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    namespace = dict(ring_patch=ring)
    exec(compile(block, str(page), 'exec'), namespace)
    assert namespace['topology'].hole_count == 1


def test_reader_locates_the_two_projected_holes():
    from devtools.benchlab.local_polygonal_interface import (
        FOOTPRINT_TWO_HOLES,
        B,
        capture,
    )
    from topomt import pyunitwizard as puw

    topo = capture(FOOTPRINT_TWO_HOLES, probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    patch = topo.evaluate_projected_interface(
        aid,
        axis='x',
        maximum_gap=puw.quantity(0.25, 'nm'),
        subfootprints=[f'chain_id == "{c}"' for c in 'ACDEFGB'],
    )
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('### Locate individual holes in a footprint', 1)[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    namespace = dict(two_hole_patch=patch)
    exec(compile(block, str(page), 'exec'), namespace)
    assert [str(hole.area_nm2) for hole in namespace['holes']] == ['11/128', '3/32']


def test_reader_tracks_relief_between_directions():
    from devtools.benchlab.bounded_feature_ownership import _capture
    from devtools.benchlab.directional_dry_relief import _paired_roof

    topo = _capture(_paired_roof(True))
    namespace = {
        f'along_{axis}': topo.discover_dry_reliefs(axis=axis) for axis in ('x', 'z')
    }
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split(
        '### Follow relief candidates across directions', 1
    )[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    exec(compile(block, str(page), 'exec'), namespace)
    report = namespace['comparison']
    assert report.first_without_overlap == (0,)
    assert str(report.links[0].extents.intersection_nm3) == '1/12'


def test_reader_compares_the_resampled_roof():
    from devtools.benchlab.bounded_feature_ownership import _capture
    from devtools.benchlab.directional_dry_relief import _nearby_roofs

    cases = _nearby_roofs()
    namespace = {
        name: _capture(cases[name]).discover_dry_reliefs(axis='z').candidates[0]
        for name in ('original', 'resampled')
    }
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('### Compare qualified relief extents', 1)[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    exec(compile(block, str(page), 'exec'), namespace)
    assert str(namespace['comparison'].intersection_nm3) == '2/3'
    assert namespace['comparison'].symmetric_difference_nm3 == 0


def test_reader_discovers_the_folded_roof_relief():
    from devtools.benchlab.bounded_feature_ownership import _capture
    from devtools.benchlab.multisite_dry_relief import _model

    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('### Discover dry relief candidates', 1)[1]
    block = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    namespace = dict(topo=_capture(_model('pair')))
    exec(compile(block, str(page), 'exec'), namespace)
    (candidate,) = namespace['discovery'].candidates
    assert str(candidate.volume_nm3) == '5/6'
    assert candidate.partition.status == 'unresolved'


def test_reader_recovers_channel_and_opening_spatial_supports():
    example = run_reader_page(
        'reading_topography.md',
        before_heading='Which exit can a walker reach from here?',
    )
    support, openings = example['channel_support'], example['mouth_supports']
    assert len({support, *openings}) == 3
    assert support.dimension == 3 and all(o.dimension == 2 for o in openings)
    assert all(o.context == support.context for o in openings)


def test_chain_reader_distinguishes_two_interiors_on_the_same_channel():
    from devtools.benchlab import axial_chain_reference as study
    from devtools.benchlab.motif_qualification import _capture

    topo, _, (parent,), _ = _capture(study.model(), 'python')
    namespace: dict[str, Any] = dict(topo=topo, feature_id=parent.feature_id)
    for path, heading in (
        (GUIDE / 'reading_topography.md', '### Read several chambers in order'),
        (study.CASE / 'axial_chain.md', '## Follow the central passage'),
    ):
        section = path.read_text().split(heading, 1)[1]
        source = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
        exec(compile(source, str(path), 'exec'), namespace)
    assert namespace['inside'] == [1, 2]
    assert namespace['first_joins'] == [1, 2]
    assert namespace['room_volumes'] == pytest.approx(
        [0.189313, 0.107678, 0.236716, 0.372940], abs=1e-6
    )
    assert namespace['central_area'] == pytest.approx(0.00639434, abs=1e-8)
    assert not topo.get_part_of_relations(parent.feature_id)


def test_serial_readers_locate_the_shared_wall_in_registered_chambers():
    from devtools.benchlab.axial_chain_readback import captured_channel
    from devtools.benchlab.axial_chain_reference import CASE

    topo = captured_channel()
    (channel,) = topo.get_features(by='type', value='channel')
    namespace: dict[str, Any] = dict(topo=topo, feature_id=channel.feature_id)
    for path, heading in (
        (GUIDE / 'reading_topography.md', '### Register every room in a chain'),
        (CASE / 'axial_chain.md', '## Which atoms line the two interior chambers?'),
    ):
        section = path.read_text().split(heading, 1)[1]
        source = section.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
        exec(compile(source, str(path), 'exec'), namespace)
    assert namespace['room_ids'] == namespace['registered']
    assert namespace['passages'] == [[0], [0, 1], [1, 2], [2]]
    assert namespace['common'] == [8, 9, 10, 11]
    assert namespace['contacts'] == pytest.approx(
        [0.599319, 0.443622, 0.736167, 0.945187], abs=1e-6
    )


def test_capacity_reader_locates_the_two_chamber_peaks_and_central_throat():
    from devtools.benchlab.motif_qualification import _capture
    from devtools.benchlab.tube_core_fields import fixture

    topo, _, (parent,), _ = _capture(fixture(0.215, 'original'), 'python')
    page = GUIDE / 'reading_topography.md'
    section = (
        page.read_text()
        .split('### Locate a chamber peak and the throat between chambers', 1)[1]
        .split('\n## ', 1)[0]
    )
    fence = '```'
    block = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    namespace = dict(topo=topo, feature_id=parent.feature_id)
    exec(compile(block, str(page), 'exec'), namespace)
    result = namespace['capacity']
    assert result['status'] == 'resolved'
    assert len(result['cores']) == 2
    (throat,) = result['throats']
    assert throat['position_nm'] == ['0', '0', '0']
    assert len(throat['routes_nm']) == 2
    chambers = section.split('### Measure the two chambers at the captured probe', 1)[1]
    block = chambers.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    exec(compile(block, str(page), 'exec'), namespace)
    readback = namespace['chambers']
    assert readback['status'] == 'resolved'
    assert len(readback['motifs']) == 2
    support = topo.get_feature_spatial_support(parent.feature_id)
    assert all(
        m['spatial_support'].context == support.context for m in readback['motifs']
    )
    registration = chambers.split('### Register the chambers within the channel', 1)[1]
    block = registration.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[
        0
    ]
    exec(compile(block, str(page), 'exec'), namespace)
    relations = topo.get_part_of_relations(parent.feature_id)
    assert {r.child_id for r in relations} == {namespace['left'], namespace['right']}
    assert all(r.parent_support == support for r in relations)
    roles = registration.split('### Which atoms line each chamber?', 1)[1]
    block = roles.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    exec(compile(block, str(page), 'exec'), namespace)
    assert namespace['common_wall'] == [4, 5, 6, 7]
    assert namespace['left_roles']['part_of'].parent_id == parent.feature_id
    example = roles.split('### What fraction of the wall do these atoms present?', 1)[1]
    block = example.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    exec(compile(block, str(page), 'exec'), namespace)
    assert namespace['ring']['count'] == 4
    assert namespace['ring']['fraction_of_known']['wall']['value'] == pytest.approx(
        0.44356, abs=1e-5
    )
    assert namespace['partial']['unknown']['atom_indices'] == (4,)
    for heading in (
        'Do the atoms form one patch?',
        'What does a separate pose occupy?',
        'How does a pose divide between chambers?',
    ):
        extract = example.split('### ' + heading, 1)[1]
        code = extract.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
        exec(compile(code, str(page), 'exec'), namespace)
    assert len(namespace['adjacent']['patches']) == 1
    assert len(namespace['diagonal']['patches']) == 2
    assert namespace['pose']['occupancy']['occupied_fraction'][
        'value'
    ] == pytest.approx(0.01124525222)
    assert namespace['pose']['contacts']['pairs'] == tuple((i, 0) for i in range(4))
    assert namespace['reader'].feature_id == namespace['left']
    local = namespace['local']
    assert [
        row['occupancy']['occupied_fraction']['value'] for row in local
    ] == pytest.approx([0.02249050444, 0.01124525222, 0.0])
    assert [row['pose']['pose_id'] for row in local] == ['inside', 'throat', 'other']


def test_chamber_reader_keeps_the_volume_in_dispute():
    from devtools.benchlab.motif_qualification import _capture
    from devtools.benchlab.nonaxial_chamber_admission import _inputs
    from topomt import pyunitwizard as puw

    model, *_ = _inputs('stepped_outlet')
    topo, _, (parent,), _ = _capture(model, 'python')
    page = GUIDE / 'reading_topography.md'
    snippet = page.read_text().split(
        '## How much of a chamber is shared by several cuts?', 1
    )[1]
    snippet = snippet.split('```{code-block} python\n', 1)[1].split('```', 1)[0]
    namespace = dict(topo=topo, feature_id=parent.feature_id, puw=puw)
    exec(compile(snippet, str(page), 'exec'), namespace)
    result = namespace['chamber_evaluation']
    assert result['extent_status'] == 'multiple_extents'
    assert puw.get_value(
        result['volume_intervals']['disputed'][0], to_unit='angstroms**3'
    ) == pytest.approx(0.6273333366)


def test_wall_reader_example_recovers_both_tied_passes():
    from devtools.benchlab.motif_qualification import _capture
    from devtools.benchlab.surface_pass import fixture

    model, _ = fixture()
    topo, _, (parent,), _ = _capture(model, 'python')
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('## Does the saddle lie on a continuous wall?', 1)[
        1
    ]
    section = section.split('\n## ', 1)[0]
    fence = '```'
    block = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    namespace = dict(
        topo=topo,
        feature_id=parent.feature_id,
        wall_atom_indices=[a.source_id for a in model.atoms if a.center[2] == 0],
    )
    exec(compile(block, str(page), 'exec'), namespace)
    result = namespace['surface_passes']
    assert result['status'] == 'connected'
    assert result['interior']['depth_join']['depth_hops'] == 0
    assert len(result['passes']) == 2


def test_layer_passage_reader_distinguishes_a_closed_cut_from_its_cap():
    from fractions import Fraction

    from devtools.benchlab.inclined_overhang import fixture
    from devtools.benchlab.motif_qualification import _capture
    from topomt import pyunitwizard as puw

    model, _, xs, _ = fixture('reclosing')
    topo, _, (parent,), _ = _capture(model, 'python')
    page = GUIDE / 'reading_topography.md'
    section = (
        page.read_text()
        .split('## Can the probe pass through a cut in a noncoplanar wall?', 1)[1]
        .split('\n## ', 1)[0]
    )
    fence = '```'
    block = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    left, right = [puw.quantity([x, 0, Fraction(77, 256)], 'nm') for x in xs]
    namespace = dict(
        topo=topo, feature_id=parent.feature_id, left=left, right=right, puw=puw
    )
    exec(compile(block, str(page), 'exec'), namespace)
    row = namespace['row']
    assert row['section']['anchor_groups'] == [[0], [1]]
    assert row['capped_volume']['anchor_groups'] == [[0, 1]]
    assert row['separators']['wall']['gaps'] == []


def test_wall_event_reader_locates_the_two_raised_wall_apertures():
    from devtools.benchlab.motif_qualification import _capture
    from devtools.benchlab.raised_wall_pass import fixture
    from topomt import pyunitwizard as puw

    model, _ = fixture()
    topo, _, (parent,), _ = _capture(model, 'python')
    page = GUIDE / 'reading_topography.md'
    section = (
        page.read_text()
        .split('## Where does a gap open or close on a wall?', 1)[1]
        .split('\n## ', 1)[0]
    )
    fence = '```'
    block = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    namespace = {'topo': topo, 'feature_id': parent.feature_id, 'puw': puw}
    exec(compile(block, str(page), 'exec'), namespace)
    assert [
        c['atom_indices']
        for e in namespace['wall']['events']
        for c in e['contacts']
        if c['aperture_change'] == 'opens'
    ] == [[6, 7], [5, 6]]

    inference = section.split('### Find the wall from two basin tracks', 1)[1]
    block = inference.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    exec(compile(block, str(page), 'exec'), namespace)
    result = namespace['inferred']
    assert result['status'] == 'resolved'
    (motif,) = result['motifs']
    assert motif['atom_indices'] == [6, 7]


def test_reader_checks_transverse_exits_on_the_groove():
    from devtools.benchlab import local_exit_reference as ref
    from devtools.benchlab.local_exit_study import _receive
    from topomt import pyunitwizard as puw

    topo, _, _ = _receive(ref.GROOVE, 1.4, 'python', ref.model_for(ref.GROOVE, 1.4))
    (parent,) = [
        feature for feature in topo.values() if feature.feature_type != 'mouth'
    ]
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('## Can the probe leave sideways?', 1)[1]
    fence = '```'
    code = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    namespace = dict(
        topo=topo,
        feature_id=parent.feature_id,
        tangent=(1, 0, 0),
        position=puw.quantity([0, 0, 5.5], 'angstroms'),
    )
    exec(compile(code, str(page), 'exec'), namespace)
    station = namespace['station']
    assert station['status'] == 'exit_witnessed'
    assert [r['direction'] for r in station['rays'] if r['status'] == 'clear'] == [
        [0, 0, 1]
    ]


def test_reader_recovers_a_turned_path_at_the_crossing():
    from fractions import Fraction

    from devtools.benchlab.motif_qualification import _capture
    from devtools.benchlab.route_escape_study import inputs
    from topomt import pyunitwizard as puw

    model, _, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, 'python')
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split(
        '## Can the probe reach an opening by turning?', 1
    )[1]
    fence = '```'
    code = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    namespace = dict(
        topo=topo,
        feature_id=parent.feature_id,
        tangent=(1, 0, 0),
        position=puw.quantity([Fraction(4, 125), 0, 0], 'nm'),
    )
    exec(compile(code, str(page), 'exec'), namespace)
    assert namespace['connected']['status'] == 'reaches_hull'
    assert len(namespace['selected']['openings']) == 2


def test_reader_reports_the_wall_of_one_lattice_lane():
    from fractions import Fraction as F

    from devtools.benchlab.motif_qualification import _capture
    from devtools.benchlab.simple_cubic_lattice import model_at
    from topomt import pyunitwizard as puw

    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('## What forms the wall of a passage segment?', 1)[
        1
    ]
    fence = '```'
    code = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    namespace = dict(
        topo=topo,
        feature_id=parent.feature_id,
        tangent=(1, 0, 0),
        position=puw.quantity([0, F(1, 4), F(1, 4)], 'nm'),
        limits=tuple(puw.quantity([F(k, 16), 0, 0], 'nm') for k in (-3, 3)),
    )
    exec(compile(code, str(page), 'exec'), namespace)
    assert namespace['result']['status'] == 'no_hull_access'
    assert len(namespace['boundary']['wall']['atoms']) == 4


def test_reader_compares_access_in_nested_route_windows():
    from devtools.benchlab.motif_qualification import _capture
    from devtools.benchlab.simple_cubic_lattice import model_at
    from topomt import pyunitwizard as puw

    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    page = GUIDE / 'reading_topography.md'
    section = page.read_text().split('## Compare access along a route', 1)[1]
    fence = '```'
    code = section.split(f'{fence}{{code-block}} python\n', 1)[1].split(fence, 1)[0]
    namespace = dict(topo=topo, feature_id=parent.feature_id)
    exec(compile(code, str(page), 'exec'), namespace)
    profile = namespace['profile']
    assert [len(r['openings']) for r in profile['intervals']] == [16, 0, 0]
    assert [len(x) for x in profile['endpoint_opening_ids']] == [1, 1]
    assert [
        puw.get_value(q, to_unit='nm')
        for q in profile['length_intervals']['no_hull_access']
    ] == [0.375, 0.375]


def test_tube_reader_finds_the_two_terminal_openings(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    result = run_reader_page('reading_topography.md')
    topo = result['topography']
    channel = result['channel']
    mouths = topo.children_of(channel.feature_id)
    assert topo.get_features(by='type', value='channel') == {channel}
    assert channel.shape_type == 'concavity' and channel.dimensionality == 2
    assert len(mouths) == 2 and mouths == topo.get_features(
        by='shape', value='boundary'
    )
    ends = [set(mouth.atom_indices) for mouth in mouths]
    assert any(end <= set(range(7)) and end for end in ends)
    assert any(end <= set(range(35, 42)) and end for end in ends)
    assert all(topo.parents_of(mouth.feature_id) == {channel} for mouth in mouths)
    profile, region = result['profile'], result['region']
    assert profile['probe_radius_nm'] == pytest.approx(0.14)
    assert set(region['mouths']) == {mouth.feature_id for mouth in mouths}
    assert sum(
        p['first_exit_probability'] for p in region['mouths'].values()
    ) == pytest.approx(1)
    assert all(p['distance_hops'] >= 0 for p in region['mouths'].values())
    assert result['pair']['status'] == 'connected'
    assert result['pair']['start']['feature_id'] == channel.feature_id
    assert result['pair']['route']['crossings']
    assert result['trial']['original_route'] == result['pair']['route']
    assert result['trial']['removed_crossings']
    assert result['passage']['status'] == 'connected'
    assert result['through']['feature_id'] == channel.feature_id
    assert result['through']['other_patch_ids'] == []
    assert result['axial_throat']['axis_nm'] is not None
    assert result['axial_throat']['reason'] == 'blocked_chord'
    assert result['route_clearance']['status'] == 'measured'
    assert result['route_clearance']['limiting_positions']
    axis = result['tube_axis']
    assert axis.status == 'measured' and axis.objective == 'tube axis'
    assert axis.clearance['route_nm'] == result['route_clearance']['route_nm']
    assert len(axis.spans) == 7
    rings = result['ring_lengths']
    assert rings['coverage']['value'] == 1
    assert rings['labels']['end']['fraction_of_known']['value'] == pytest.approx(
        0.01424854260201543
    )
    assert result['junctions']['status'] == 'candidates'
    assert [row['degrees'] for row in result['junctions']['topologies']] == [[3]]
    inferred = result['channel_motifs']
    assert inferred['strategy'] == 'wall'
    assert [row['degree'] for row in inferred['motifs']] == [3]
    physical_junction = result['physical_junction']
    assert physical_junction['status'] == 'supported'
    assert physical_junction['extent_status'] == 'multiple_extents'
    assert len(physical_junction['common_extent_groups']) == 1
    assert result['section_partition']['status'] == 'separating'
    assert len(result['section_partition']['portals']) == 1
    assert result['crossing']['area_status'] == 'bounded'
    lo, hi = result['crossing']['area_interval']
    assert (
        0
        < result['puw'].get_value(lo, to_unit='nm**2')
        <= result['puw'].get_value(hi, to_unit='nm**2')
    )
    assert sorted(
        len(row['opening_ids'])
        for row in result['section_partition']['remaining_components']
    ) == [1, 1]
    middle, *terminal_parts = sorted(
        result['joint_partition']['remaining_components'],
        key=lambda row: len(row['opening_ids']),
    )
    assert result['joint_partition']['status'] == 'separating'
    assert not middle['opening_ids'] and len(middle['boundary_portal_ids']) == 2
    assert sorted(len(part['opening_ids']) for part in terminal_parts) == [1, 1]
    assert result['axis_access'] == ['open', 'enclosed']
    assert result['axis']['escape']['status'] == 'bracketed'
    mixed = result['mixed']
    depths = result['depths']
    assert set(depths) == mixed.get_features(
        by='shape', value='concavity', as_feature_ids=True
    )
    seen: set[int] = set()
    for fid, depth in depths.items():
        assert seen.isdisjoint(depth['regions'])
        seen.update(depth['regions'])
        if mixed[fid].feature_type == 'pocket':
            assert depth['max_depth_hops'] == 9
            assert len(depth['deepest_region_ids']) == 4
            (opening,) = depth['openings'].values()
            assert mixed.parents_of(opening['mouth_id']) == {mixed[fid]}
        else:
            assert mixed[fid].feature_type == 'void'
            assert not depth['openings'] and depth['max_depth_hops'] is None
    assert len(depths) == 3 and len(seen) == 250
    depth_motifs = result['depth_motifs']
    assert depth_motifs['feature_id'] == result['pocket'].feature_id
    assert depth_motifs['cut']['depth_hops'] == 8
    assert sorted(
        i for group in depth_motifs['cut']['groups'] for i in group['region_ids']
    ) == sorted(
        i for i, row in depth_motifs['regions'].items() if row['depth_hops'] >= 8
    )
    assert {
        i
        for c in depth_motifs['cores']
        for i in c['plateau_region_ids']
        if c['depth_hops'] == 9
    } == set(depths[result['pocket'].feature_id]['deepest_region_ids'])
    capacity = result['capacity']
    assert capacity['feature_id'] == channel.feature_id
    assert [r['probe_radius_nm'] for r in capacity['levels']] == pytest.approx(
        [0.18, 0.16, 0.14]
    )
    assert capacity['levels'][-1]['from_capture']
    assert capacity['levels'][-1]['regions'][0]['region_ids'] == channel.region_ids
    assert result['gate_counts'] == {'POC-1': (4, 2, 6), 'POC-2': (4, 2, 6)}
    assert 0.0505 < result['shared_lo'] < result['shared_hi'] < 0.0798
    assert result['bodies']['overlap']['status'] == 'bounded'
    assert result['bodies']['union']['status'] == 'unresolved'
    assert result['bodies']['dry']['union']['status'] == 'exact'
    reach = result['gate_reach']
    assert reach['status'] == 'bounded'
    assert reach['component_keys'].keys() == result['gate_counts'].keys()
    assert result['gate_shares'] == pytest.approx(
        {'outside': 0, 'clash': 0, 'reached': 75, 'unreached': 25, 'shared': 25}
    )
    assert len(reach['by_owner_set']) == 4
    for part in reach['by_owner_set'].values():
        assert result['pose_percent'](part) == pytest.approx(25)
    for part in reach['by_feature'].values():
        assert result['pose_percent'](part) == pytest.approx(50)
    assert len(result['groove_shores']) == 74
    assert len(result['reached_pairs']) == 15
    assert len(result['reached_shores']) == 14
    assert result['pose']['status'] == 'reached'
    assert len(result['remote_only']) == 8
    assert len(result['shared_shores']) == 13
    coverage = result['coverage']
    assert coverage['union']['status'] == 'bounded'
    assert 8.02 < result['covered_lo'] < result['covered_hi'] < 8.17
    assert result['local_lo'] + result['remote_lo'] > result['total_hi']
    shores = result['shore_areas']
    assert len(shores['shores']) == 74
    assert not shores['refined'] and not shores['undecided']
    assert 65.49 < result['shore_lo'] < result['shore_hi'] < 82.32
    assert 15.24 < result['missed_lo'] < result['missed_hi'] < 28.00
    assert 13.46 < result['missed_on_known'] < 13.47
    sweep = result['dry_sweep']
    assert sweep['atom_indices'] == [109, 111, 113, 127]
    assert sweep['tetrahedron_id'] == coverage['dry_tetrahedron_id']
    assert sweep['union']['status'] == 'bounded'
    assert 7.59 < result['swept_lo'] < result['swept_hi'] < 7.79
    assert 6.03 < result['both_lo'] < result['both_hi'] < 6.21
    survey = result['past_beach']
    assert survey['union']['status'] == 'unresolved'
    assert survey['union']['volume'] is None
    assert len(survey['cells']) == 704 and survey['undecided']
    assert result['distant_reach']
    assert 46.37 < result['survey_lo'] < result['survey_hi'] < 215.11
    assert result['source']['tetrahedron_id'] != result['target']['wet_tetrahedron_id']
    assert all(
        result['reach']['shores'][pid]['regions'] == s['regions']
        for pid, s in result['groove_shores'].items()
    )
    assert result['pocket_volumes'] == pytest.approx(
        {'POC-1': 15.988677875627, 'POC-2': 15.988677875627}
    )
    assert result['pocket_locations'] == {'POC-1': 'free', 'POC-2': 'free'}
    assert result['mean']['location'] == 'blocked'
    assert result['probe_position'] is result['mean']['witness']
    assert result['gate_areas'] == pytest.approx(
        {'POC-1': 26.024337712942, 'POC-2': 26.024337712942}
    )
    assert result['single_exit']['mouth_id'] is None
    assert len(result['single_exit']['patch_ids']) == 8
    assert result['available'] == pytest.approx(31.977355751254)
    assert result['balance']['enclosed']['status'] == 'exact'
    assert result['balance']['fit'] == result['balance']['ocean']
    assert result['hidden_balance']['fit'] == result['balance']['fit']
    assert not result['hidden']
    assert result['reasons'] == ['below_min_size', 'below_min_size']
    assert sorted(result['wall_atoms'].values()) == [[0, 1, 2, 3], [0, 1, 4, 5]]
    assert sorted(result['touchable'].values()) == [[0, 1, 2, 3], [0, 1, 4, 5]]
    assert all(ids == list(range(6)) for ids in result['supports'].values())
    assert result['wall_totals'] == pytest.approx(
        {'POC-1': 13.491480, 'POC-2': 13.491480}
    )
    assert result['contact_totals'] == pytest.approx(
        {'POC-1': 4.057271, 'POC-2': 4.057271}
    )
    assert result['lattice_results'] == {
        'perfect': ('percolating', 'neutral', 49, 0),
        'jittered': ('channel', 'concavity', 49, 49),
    }


def test_saved_castp_reader_uses_the_original_measurement():
    result = run_reader_page('interpreting_results.md')
    pocket = result['pocket']
    assert pocket.source == 'CASTp' and pocket.source_id == 'Pocket 1'
    assert result['area'] == pytest.approx(283.364)
    run = result['saved'].provider_runs[pocket.provider_run_id]
    assert pocket.external_measurements['length'].run_id == run.run_id


def test_ridge_line_and_regional_crest_have_distinct_catalogue_dimensions():
    ridge = BaseFeature(feature_type='ridge')
    cap = BaseFeature(feature_type='ridge_cap')
    assert (ridge.shape_type, ridge.dimensionality) == ('boundary', 1)
    assert (cap.shape_type, cap.dimensionality) == ('convexity', 2)


def test_reader_distinguishes_a_filtered_shell_from_an_excluded_probe():
    baseline, _, _ = public_result('shell_with_opening', 1.4)
    filtered, _, _ = public_result('shell_with_opening', 1.4, min_size=36)
    excluded, _, _ = public_result('shell_with_opening', 5.0)
    assert baseline.info()['by_type'] == {'pocket': 1, 'mouth': 1}
    assert not filtered and not excluded
    assert [c['component_key'] for c in filtered.dfnd.raw['wet_components']] == [
        c['component_key'] for c in baseline.dfnd.raw['wet_components']
    ]
    assert excluded.dfnd.raw['wet_components'] == []


def test_feature_map_covers_registered_scientific_types_and_keeps_shape_names_unique():
    table = (
        (GUIDE / 'feature_hierarchy_doc.md').read_text().split('## Which features')[0]
    )
    for kind, cls in _FEATURE_TYPE_REGISTRY.items():
        if kind in {'base_feature', 'feature_0d', 'feature_1d', 'feature_2d'}:
            continue
        assert f'`{cls.__name__}`' in table
    entries = [
        name for names in _FEATURE_TYPES_BY_SHAPE_TYPE.values() for name in names
    ]
    assert len(entries) == len(set(entries))
