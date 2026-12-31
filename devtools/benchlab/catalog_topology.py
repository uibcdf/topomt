"""Follow independently checked catalog regions into public Topography."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from typing import Literal

import topomt as tpm
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import point_is_free
from devtools.reference_validator.verify.polytope import _evaluate
from topomt import pyunitwizard as puw
from topomt.dfnd.data import DFNDData
from topomt.features import Channel, Mouth, Percolating, Pocket, Void

ROOT = Path(__file__).resolve().parents[2]
STUDIES = ROOT / 'docs/content/benchlab/synthetic'
PDBS = {
    case: ROOT / 'topomt/data/synthetic' / f'{catalog_name}.pdb'
    for case, catalog_name in (
        ('flat_slab', 'pathological_flat_slab'),
        ('branched_tube_y', 'branched_tube_y'),
        ('u_channel', 'pathological_u_channel'),
        ('conical_channel', 'pathological_conical_channel'),
        ('mixed_radii_shell', 'pathological_mixed_radii_shell'),
        ('marginal_gate_sphere', 'pathological_marginal_gate_sphere'),
        ('edge_cavity', 'pathological_edge_cavity'),
        ('toroidal_void', 'pathological_toroidal_void'),
        ('curved_tube_120', 'curved_tube_120'),
        ('parallel_plates', 'pathological_parallel_plates'),
        ('oblate_void', 'pathological_oblate_void'),
        ('flask_cryptic', 'flask_cryptic'),
        ('swiss_cheese_percolating', 'swiss_cheese_percolating'),
        ('argon_cube', 'argon_cube'),
        ('asymmetric_dumbbell', 'asymmetric_dumbbell'),
        ('two_openings_pinhole', 'two_openings_pinhole'),
        ('void_with_island', 'void_with_island'),
        ('surface_groove', 'surface_groove'),
        ('pathological_thin_tube_r25', 'pathological_thin_tube_r25'),
        ('pathological_two_balls', 'pathological_two_balls'),
        ('blind_well_d6_r6', 'blind_well_d6_r6'),
        ('pathological_patchy_sphere', 'pathological_patchy_sphere'),
        ('nested_spheres', 'nested_spheres'),
        ('solid_ball_control', 'solid_ball_control'),
        ('rough_surface', 'rough_surface'),
        ('two_voids_gap14', 'two_voids_gap14'),
        ('three_body_junction', 'three_body_junction'),
        ('helical_tube', 'helical_tube'),
        ('pathological_thin_tube_r20', 'pathological_thin_tube_r20'),
        ('pathological_thin_tube_r30', 'pathological_thin_tube_r30'),
        ('thin_tube_r35', 'thin_tube_r35'),
        ('pathological_perfect_cube', 'pathological_perfect_cube'),
        ('pathological_jittered_cube', 'pathological_jittered_cube'),
    )
}
PDBS['open_u_channel'] = STUDIES / 'open_u_channel' / 'input.pdb'
PDBS['mixed_radii_shell_uniform'] = STUDIES / 'mixed_radii_shell' / 'uniform.pdb'
CASES = tuple(PDBS)
REFERENCE_VARIANTS = {
    'mixed_radii_shell_uniform': STUDIES
    / 'mixed_radii_shell'
    / 'uniform_reference_v1.json',
}


def read_reference(case: str) -> dict:
    """Read the portable receipt and bind it to the original catalog file."""
    path = REFERENCE_VARIANTS.get(case, STUDIES / case / 'reference_v1.json')
    receipt = json.loads(path.read_text())
    if (
        receipt['schema'] != 'topomt.benchlab.catalog-topology-reference/1'
        or receipt['case'] != case
        or receipt['pdb_sha256'] != sha256(PDBS[case].read_bytes()).hexdigest()
    ):
        raise ValueError('Reference receipt and catalog PDB differ')
    return receipt


def run(
    case: str,
    probe_angstroms: float,
    *,
    backend: Literal['auto', 'python', 'rust'] = 'auto',
) -> tpm.Topography:
    """Query one original catalog PDB with strict connectivity and one worker."""
    return run_pdb(PDBS[case], probe_angstroms, backend=backend)


def run_pdb(
    pdb: Path,
    probe_angstroms: float,
    *,
    backend: Literal['auto', 'python', 'rust'] = 'auto',
) -> tpm.Topography:
    """Apply the same query to inputs with an independent reference format."""
    return tpm.get_topography(
        str(pdb),
        method='dfnd',
        probe_radius=puw.quantity(probe_angstroms, 'angstroms'),
        connectivity_policy='shared_faces',
        min_size=0,
        backend=backend,
        workers=1,
    )


def _received_model(dfnd: DFNDData, digest: str) -> Model:
    net = dfnd.network
    atoms = tuple(
        Atom(int(i), point(x), Fraction(float(r)))
        for i, x, r in zip(
            net.atom_indices_map, net.atom_coords.tolist(), net.atom_radii, strict=True
        )
    )
    axes = tuple(zip(*(a.center for a in atoms)))
    box = Box(point(tuple(map(min, axes))), point(tuple(map(max, axes))))
    return Model(
        atoms,
        Fraction(dfnd.dfn.query.probe_radius),
        box,
        digest,
        interpretation='received_binary64_nm',
    )


def _component_openings(graph: dict, model: Model, profile: dict) -> Counter:
    centers = {atom.source_id: atom.center for atom in model.atoms}
    planes = [tuple(int(value) for value in row) for row in profile['hull_planes']]
    support = {}
    for patch in graph['patches']:
        if not patch['on_hull']:
            continue
        face = [centers[i] for i in patch['atom_indices']]
        witness = point([Fraction(value) for value in patch['witness_nm']])
        (index,) = [
            i
            for i, plane in enumerate(planes)
            if _evaluate(plane, witness) == 0
            and all(_evaluate(plane, vertex) == 0 for vertex in face)
        ]
        support[patch['id']] = index
    # A physical hull face may be triangulated differently. Use its plane
    # while retaining the grouping of the patches into independent openings.
    openings = {
        entry['id']: tuple(sorted({support[i] for i in entry['patch_ids']}))
        for entry in graph['openings']
    }
    return Counter(
        tuple(sorted(openings[i] for i in row['opening_ids']))
        for row in graph['components']
    )


def _check_cube_windows(graph: dict, expected_windows: list[str]) -> None:
    """Keep one opening in each certified window of the frozen cubic grids."""
    negative_face = Fraction('-0.8')
    face_depth = Fraction('0.05')
    spacing = Fraction('0.35')
    observed: Counter[str | None] = Counter()
    for opening in graph['openings']:
        windows: set[str | None] = set()
        for patch_id in opening['patch_ids']:
            xyz = point([Fraction(v) for v in graph['patches'][patch_id]['witness_nm']])
            sides = [
                i for i, v in enumerate(xyz) if abs(v - negative_face) < face_depth
            ]
            if len(sides) != 1:
                windows.add(None)
                continue
            (axis,) = sides
            u, v = [
                (x - negative_face) // spacing + 1
                for i, x in enumerate(xyz)
                if i != axis
            ]
            windows.add(f'negative_{"xyz"[axis]}_{u}_{v}')
        # The exposed sides share one opening outside the sampled windows.
        window = next(iter(windows)) if len(windows) == 1 else None
        observed[window] += 1
    assert observed == Counter([*expected_windows, None])


def _check_public(topo: tpm.Topography, graph: dict) -> Counter:
    parents = {
        getattr(f, 'component_key'): f
        for f in topo.values()
        if not isinstance(f, Mouth)
    }
    assert len(parents) == len(graph['components'])
    openings = {row['id']: row for row in graph['openings']}
    assert Counter(
        patch for row in openings.values() for patch in row['patch_ids']
    ) == Counter(p['id'] for p in graph['patches'] if p['on_hull'])
    assert Counter(
        opening for row in graph['components'] for opening in row['opening_ids']
    ) == Counter(openings.keys())
    used_mouths = set()
    for row in graph['components']:
        feature = parents[row['component_key']]
        assert getattr(feature, 'region_ids') == row['region_ids']
        assert getattr(feature, 'classification')['scope'] == 'topological_family'
        expected = [openings[i] for i in row['opening_ids']]
        signature = getattr(feature, 'signature')
        assert signature['resident']
        assert signature['n_mouths'] == len(expected)
        children = topo.children_of(feature.feature_id)
        if signature['exposed']:
            assert type(feature) is Percolating
            assert not children
            continue
        family = {0: Void, 1: Pocket}.get(len(expected), Channel)
        assert type(feature) is family
        assert len(children) == len(expected)
        by_key = {o['external_link_key']: o for o in expected}
        for mouth in children:
            assert isinstance(mouth, Mouth)
            assert mouth.feature_id not in used_mouths
            used_mouths.add(mouth.feature_id)
            opening = by_key.pop(getattr(mouth, 'external_link_key'))
            assert opening['component_id'] == row['id']
            assert mouth.patch_ids == opening['patch_ids']
            assert topo.parents_of(mouth.feature_id) == {feature}
        assert not by_key
    assert len(topo.features) == len(parents) + len(used_mouths)
    return Counter(f.feature_type for f in topo.values())


def inspect(topo: tpm.Topography, receipt: dict, profile: dict) -> dict:
    """Compare native and public incidence to the independently checked model."""
    dfnd: DFNDData = getattr(topo, 'dfnd')
    model = _received_model(dfnd, receipt['pdb_sha256'])
    assert model.digest == profile['input_box_model_sha256'], (
        'Received steric model changed'
    )
    graph = dfnd.dfn.region_graph
    assert graph is not None and graph['domain'] == 'closed_atomic_center_hull'
    expected_regions = Counter(
        tuple(sorted(tuple(patch) for patch in region['openings']))
        for region in profile['regions']
    )
    assert _component_openings(graph, model, profile) == expected_regions

    witnesses = {
        node['id']: point([Fraction(value) for value in node['witness_nm']])
        for node in graph['nodes']
    }
    hull = [p for p in graph['patches'] if p['on_hull']]
    assert all(point_is_free(model, x) for x in witnesses.values())
    assert all(
        point_is_free(model, point([Fraction(value) for value in p['witness_nm']]))
        for p in hull
    )
    if 'cube_lattice_windows' in profile:
        _check_cube_windows(graph, profile['cube_lattice_windows'])
    if 'sealed_lattice_cells' in profile:
        # Covered planes isolate these cells. Recounting only the 25 regions
        # could miss a simultaneous merger and split in different cells.
        pitch = Fraction('0.4')
        cells = []
        for row in graph['components']:
            local = [witnesses[i] for i in row['region_ids']]
            assert all(-pitch < x[2] < 0 for x in local)
            (cell,) = {
                (int((x + 1) // pitch), int((y + 1) // pitch)) for x, y, _ in local
            }
            cells.append(cell)
        assert sorted(cells) == [
            tuple(cell) for cell in profile['sealed_lattice_cells']
        ]
    if profile.get('separate_x_mouths'):
        sides = []
        for entry in graph['openings']:
            values = [
                Fraction(graph['patches'][i]['witness_nm'][0])
                for i in entry['patch_ids']
            ]
            assert all(values)
            (side,) = {value > 0 for value in values}
            sides.append(side)
        assert sorted(sides) == [False, True]

    families = _check_public(topo, graph)
    assert families == profile['public_families']
    if not profile['regions']:
        dry = dfnd.dfn.components.dry
        solid = {c['tetrahedron_id'] for c in graph['cells'] if c['rule'] != 'flat'}
        assert Counter(i for b in dry for i in b.node_indices) == Counter(solid)
        dry_edges: set[tuple[int, int]] = set()
        for bank in dry:
            record = bank.raw_record
            assert record is not None
            dry_edges.update(
                (r['source_tetrahedron_id'], r['target_tetrahedron_id'])
                for r in record['dry_edges']
            )
        assert dry_edges == {
            (i, j)
            for i in solid
            for j in dfnd.mesh.neighbors(i)
            if i < j and j in solid
        }
        assert not witnesses and not hull
    return {
        'regions': len(graph['components']),
        'openings': len(graph['openings']),
        'public_families': dict(sorted(families.items())),
        'region_witnesses': len(witnesses),
        'hull_face_witnesses': len(hull),
    }
