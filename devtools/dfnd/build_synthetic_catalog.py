"""Build the DFND synthetic-shape catalog: write PDBs + an auto-labelled README.

Each catalog entry is a controlled atomic-ball input with an intended study.
Construction labels are hypotheses, not independent geometric certificates.
This script writes one PDB per entry to ``topomt/data/synthetic`` and regenerates
``README.md`` with the DFND characterization at the documented probe radius.
Registered historical PDB aliases retain their original bytes.

The battery is meant to grow (parametric variants of a shape are first-class
entries). Add tuples to ``CATALOG`` and re-run. Design notes:
``devguide/DFND/synthetic_benchmarks.md``.
"""

import re
from collections import Counter
from pathlib import Path

import numpy as np

from topomt.dfnd import synthetic as syn
from topomt.dfnd.graph import DelaunayFlowNetwork

OUTPUT_DIR = Path('topomt/data/synthetic')
SIGNIFICANT_RESIDENTS = 5
PDB_ALIASES: dict[str, str] = {'pathological_thin_tube': 'pathological_thin_tube_r25'}
_SOURCE_PDB_DIR = Path(__file__).resolve().parents[2] / OUTPUT_DIR


def _argon_points(points):
    """Hand-placed argon coordinates -> ``(coords, radii)``.

    For the convexity/protrusion probes, whose few atoms are positioned by hand
    rather than produced by a parametric generator in ``synthetic``.
    """
    coords = np.asarray(points, dtype=float)
    radii = np.full(len(coords), syn.ARGON_VDW_RADIUS)
    return syn.SyntheticSystem(coords, radii)


# (name, builder -> SyntheticSystem, probe_radius, expected-by-construction note)
CATALOG = [
    # --- baseline / original battery ---
    (
        'argon_cube',
        lambda: syn.argon_cube(),
        1.3,
        '8 argon vertices of a cube with a nominal closure radius of 1.4 Å. '
        'The frozen PDB closes between 1.4005 and 1.4006 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/argon_cube/index.md)',
    ),
    (
        'tetrahedron_void',
        lambda: syn.tetrahedron(edge=6.0),
        1.4,
        'minimal 4-atom cell (sanity baseline)',
    ),
    (
        'hollow_sphere_void',
        lambda: syn.hollow_sphere(10.0, 3.5, jitter=0.1, seed=0),
        1.4,
        'dense shell with a split opening at smaller probes and a sealed interior at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/hollow_sphere_void/index.md)',
    ),
    (
        'hollow_sphere_pocket',
        lambda: syn.hollow_sphere_with_opening(10.0, 3.5, 30.0, jitter=0.1, seed=0),
        1.4,
        'one polar opening at 1.4 Å and a sealed interior at 3.576223 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/hollow_sphere_pocket/index.md)',
    ),
    (
        'hollow_sphere_leaky',
        lambda: syn.hollow_sphere(12.0, 4.5, jitter=0.1, seed=0),
        1.8,
        '77 exits at 1.0 Å, four at 1.4 Å and a sealed interior at 1.8 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/hollow_sphere_leaky/index.md)',
    ),
    (
        'straight_tube_wide_sparse',
        lambda: syn.cylinder_tube(20.0, 6.0, 3.5, jitter=0.1, seed=0),
        1.4,
        'straight tube, ring radius 6 A and nominal sampling 3.5 A; '
        'characterize passage and lateral coverage independently of graph labels',
    ),
    (
        'straight_tube_narrow_dense',
        lambda: syn.cylinder_tube(20.0, 3.5, 2.5, jitter=0.1, seed=0),
        1.4,
        'straight tube, ring radius 3.5 A and nominal sampling 2.5 A; '
        'independent BenchLab references and unresolved physical/public receiving',
    ),
    (
        'dumbbell',
        lambda: syn.dumbbell(7.0, 12.5, 3.5, jitter=0.1, seed=0),
        1.4,
        'two chambers + throat: 1 void @1.4, 2 voids @2.2 (volume != connectivity)',
    ),
    (
        'solid_ball_control',
        lambda: syn.solid_ball(8.0, 3.5, jitter=0.1, seed=0),
        1.4,
        '27 free regions at 1.0 Å and full exclusion at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/solid_ball_control/index.md)',
    ),
    # --- batch A: simple shapes (+ parametric variants) ---
    (
        'blind_well_d6_r6',
        lambda: syn.blind_well(6.0, 6.0, seed=0),
        1.4,
        'shallow bored well with one pocket at 1.4 Å and two at 2.2 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/blind_well_d6_r6/index.md)',
    ),
    (
        'blind_well_d8_r6',
        lambda: syn.blind_well(6.0, 8.0, seed=0),
        1.4,
        'deep bored well -> pocket (1 mouth)',
    ),
    (
        'blind_well_d12_r6',
        lambda: syn.blind_well(6.0, 12.0, seed=0),
        1.4,
        'very deep bored well -> pocket (depth layers)',
    ),
    (
        'slab_pore_r4_t6',
        lambda: syn.slab_with_pore(4.0, 6.0, seed=0),
        1.4,
        'one through-pore and two separately verified openings in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/slab_pore_r4_t6/index.md)',
    ),
    (
        'two_voids_gap14',
        lambda: syn.two_voids(8.0, 3.5, 14.0, seed=0),
        1.4,
        'two enclosed interiors and a separate open gap in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/two_voids_gap14/index.md)',
    ),
    (
        'surface_bowl_shallow_d2',
        lambda: syn.surface_bowl(9.0, 2.0, seed=0),
        1.4,
        'shallow dent -> open pocket + surface texture',
    ),
    (
        'surface_bowl_deep_d6',
        lambda: syn.surface_bowl(9.0, 6.0, seed=0),
        1.4,
        'deeper bowl -> dominant open pocket + surface texture',
    ),
    (
        'surface_groove',
        lambda: syn.surface_groove(seed=0),
        1.4,
        'elongated open trench with a checked longitudinal route and one upper opening in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/surface_groove/index.md)',
    ),
    (
        'surface_cleft',
        lambda: syn.surface_cleft(seed=0),
        1.4,
        'deep radial cut compared with the open trench in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/surface_cleft/index.md)',
    ),
    (
        'surface_funnel',
        lambda: syn.surface_funnel(seed=0),
        1.4,
        'radial cut with a local widening measured in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/surface_funnel/index.md)',
    ),
    # --- batch B: average-complexity shapes (+ parametric variants) ---
    (
        'branched_tube_y',
        lambda: syn.branched_tube(11.0, 5.0, seed=0),
        1.4,
        'three-arm junction and separate wall pockets, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/branched_tube_y/index.md)',
    ),
    (
        'nested_spheres',
        lambda: syn.nested_spheres(14.0, 7.0, seed=0),
        1.4,
        'core void and intershell region with 69 enclosed descendants at 2.2 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/nested_spheres/index.md)',
    ),
    (
        'curved_tube_120',
        lambda: syn.curved_tube(12.0, 120.0, 5.0, seed=0),
        1.4,
        'a bent passage with two connected ends at 1.4 Å and separate pockets at 3.0 Å, '
        'checked in [BenchLab](../../../docs/content/benchlab/synthetic/curved_tube_120/index.md)',
    ),
    (
        'flask_neck_narrow',
        lambda: syn.flask(neck_radius=2.5, seed=0),
        1.4,
        'paired narrow-neck access at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/flask_neck_narrow/index.md)',
    ),
    (
        'flask_neck_wide',
        lambda: syn.flask(neck_radius=5.0, seed=0),
        1.4,
        'paired wide-neck access at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/flask_neck_wide/index.md)',
    ),
    (
        'two_openings_pinhole',
        lambda: syn.hollow_sphere_two_openings(
            opening1_half_angle_deg=35.0, opening2_half_angle_deg=10.0, seed=0
        ),
        1.4,
        'the off-axis mouth near the small cap is free at 1.0 Å and closes by 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/two_openings_pinhole/index.md)',
    ),
    (
        'two_openings_open',
        lambda: syn.hollow_sphere_two_openings(
            opening1_half_angle_deg=35.0, opening2_half_angle_deg=25.0, seed=0
        ),
        1.4,
        'two polar openings at 1.4 Å with separate closure thresholds in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/two_openings_open/index.md)',
    ),
    # --- batch C: sophisticated / anomalous shapes (+ parametric variants) ---
    (
        'asymmetric_dumbbell',
        lambda: syn.asymmetric_dumbbell(8.0, 5.0, 11.0, seed=0),
        1.4,
        'unequal chambers with a certified detour at 1.4 Å and separate voids at 2.2 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/asymmetric_dumbbell/index.md)',
    ),
    (
        'swiss_cheese_percolating',
        lambda: syn.swiss_cheese(11.0, 4.5, 7.0, seed=0),
        1.4,
        '27 connected chamber centers with 92 or six openings, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/swiss_cheese_percolating/index.md)',
    ),
    (
        'swiss_cheese_sparse',
        lambda: syn.swiss_cheese(11.0, 4.0, 8.0, seed=0),
        1.4,
        '27 nominal cut centers and three free regions at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/swiss_cheese_sparse/index.md)',
    ),
    (
        'void_with_island',
        lambda: syn.void_with_island(11.0, 3.0, seed=0),
        1.4,
        'connected cavity with an internal obstruction, checked at 1.4 and 2.2 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/void_with_island/index.md)',
    ),
    (
        'helical_tube',
        lambda: syn.helical_tube(1.5, 8.0, 10.0, 4.5, seed=0),
        1.4,
        'helical channel with exact end-to-end paths at 1.4 and 2.2 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/helical_tube/index.md)',
    ),
    (
        'onion_shells_3',
        lambda: syn.onion_shells((18.0, 12.0, 6.0), seed=0),
        1.4,
        'eight enclosed regions separated across three bands at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/onion_shells_3/index.md)',
    ),
    # --- batch D: adversarial shapes (where other detectors can fail) ---
    # (dumbbell @ sep 12.5 above also serves the fusion/separation threshold case:
    #  1 void @1.5 -> 2 voids @1.6; orientation invariance reuses hollow_sphere_void.)
    (
        'sliver_sheet',
        lambda: syn.sliver_sheet(18.0, 3.5, seed=0),
        1.4,
        'flat sheet: no false tunnel/void (alpha-shape sliver trap)',
    ),
    (
        'pocket_intruder_open',
        lambda: syn.pocket_with_mouth_intruder(intruder=False, seed=0),
        1.4,
        '3-atom wall mouth open -> pocket',
    ),
    (
        'pocket_intruder_sealed',
        lambda: syn.pocket_with_mouth_intruder(intruder=True, seed=0),
        1.4,
        'one extra atom in the mouth seals it -> void (4th-atom intrusion)',
    ),
    (
        'flask_cryptic',
        lambda: syn.flask(neck_radius=3.0, neck_length=2.5, seed=0),
        1.4,
        'a neck with a certified detour at 1.0 Å and enclosure at 1.4 Å, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/flask_cryptic/index.md)',
    ),
    (
        'rough_surface',
        lambda: syn.rough_surface(20.0, amplitude=1.3, seed=0),
        1.4,
        'backing-layer interstices and surface openings checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/rough_surface/index.md)',
    ),
    # --- batch E: interfaces (dry banks + wet gap; see interfaces.md) ---
    (
        'two_blocks_fused',
        lambda: syn.two_blocks(gap=2.0, seed=0),
        1.4,
        'narrow gap -> dry network bridges -> one body (interface fuses)',
    ),
    (
        'two_blocks_interface',
        lambda: syn.two_blocks(gap=5.0, seed=0),
        1.4,
        'solvent-wide gap -> two dry banks + a wet interface lined by both',
    ),
    (
        'two_blocks_interface_wide_gap',
        lambda: syn.two_blocks(gap=6.3, seed=0),
        1.4,
        'wide solvent gap (>=3.4 A vdW clearance) -> two dry banks + a wet interface lined by both',
    ),
    (
        'two_blocks_interface_slabs',
        lambda: syn.two_blocks_interface_slabs(gap=5.0, seed=0),
        1.4,
        'local interface fragment: only the two facing x-layers from each block',
    ),
    (
        'three_blocks_interface',
        lambda: syn.three_blocks(gap=5.0, seed=0),
        1.4,
        'three bodies in a row -> two interfaces',
    ),
    (
        'interface_pocket',
        lambda: syn.interface_pocket(gap=2.0, pocket_radius=6.0, seed=0),
        1.4,
        'cavity at the contact plane -> buried pocket lined by both bodies',
    ),
    (
        'interface_pocket_open',
        lambda: syn.interface_pocket(gap=2.0, pocket_radius=6.0, mouth=True, seed=0),
        1.4,
        'interface cavity with a mouth -> one-mouth pocket lined by both bodies',
    ),
    (
        'three_body_junction',
        lambda: syn.three_body_junction(9.0, 5.5, seed=0),
        1.4,
        'region with certified wall contacts from all three source blocks in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/three_body_junction/index.md)',
    ),
    # --- pathological: KNOWN FAILURES (see pathological_systems.md) ---
    (
        'pathological_deep_narrow_well',
        lambda: syn.blind_well(well_radius=3.0, depth=14.0, seed=0),
        1.4,
        'FAIL: deep narrow well fragments into stacked pockets (ideal: 1 pocket)',
    ),
    (
        'pathological_long_pore',
        lambda: syn.slab_with_pore(pore_radius=3.0, thickness=14.0, seed=0),
        1.4,
        'FAIL: long pore loses through-connectivity (ideal: 1 channel)',
    ),
    (
        'pathological_flat_slab',
        lambda: syn.flat_slab(20.0, 4.0, 4.0, seed=0),
        1.4,
        'interstitial voids at 1.4 Å and full exclusion at 2.2 Å, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/flat_slab/index.md)',
    ),
    (
        'pathological_perfect_cube',
        lambda: syn.hollow_cube(8.0, 3.5, jitter=0.0, seed=0),
        1.4,
        '49 hull openings at 0.4 Å on the regular lattice, with a public Percolating in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_perfect_cube/index.md)',
    ),
    (
        'pathological_jittered_cube',
        lambda: syn.hollow_cube(8.0, 3.5, jitter=0.1, seed=0),
        1.4,
        '49 corresponding openings and a public Channel after lattice displacement in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_jittered_cube/index.md)',
    ),
    (
        'pathological_two_balls',
        lambda: syn.two_balls(6.0, 8.0, seed=0),
        1.4,
        'inter-body gap with one connected opening in the joint center hull in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_two_balls/index.md)',
    ),
    (
        'pathological_parallel_plates',
        lambda: syn.parallel_plates(separation=3.0, seed=0),
        1.4,
        'two sampled plates with a free midplane at 0.3 Å and enclosed regions at 1.4 Å, '
        'checked in [BenchLab](../../../docs/content/benchlab/synthetic/parallel_plates/index.md)',
    ),
    (
        'pathological_undersampled_sphere',
        lambda: syn.hollow_sphere(10.0, 4.6, jitter=0.1, seed=0),
        1.4,
        'sparse sampling leaves three verified exits at 1.4 Å on the stored shell in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_undersampled_sphere/index.md)',
    ),
    # thin-tube radius family: same shape, behaviour changes with the radius
    (
        'pathological_thin_tube_r20',
        lambda: syn.cylinder_tube(16.0, 2.0, 3.0, jitter=0.1, seed=0),
        1.4,
        '21 hull openings at 0.05 Å and full exclusion at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_thin_tube_r20/index.md)',
    ),
    (
        'pathological_thin_tube_r25',
        lambda: syn.cylinder_tube(16.0, 2.5, 3.0, jitter=0.1, seed=0),
        1.4,
        'off-axis passage at 0.5 Å and full exclusion at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_thin_tube_r25/index.md)',
    ),
    (
        'pathological_thin_tube',
        lambda: syn.cylinder_tube(16.0, 2.5, 3.0, jitter=0.1, seed=0),
        1.4,
        'historical alias of pathological_thin_tube_r25: identical stored '
        'coordinates, legacy PDB encoding; not an independent geometry',
    ),
    (
        'pathological_thin_tube_r30',
        lambda: syn.cylinder_tube(16.0, 3.0, 3.0, jitter=0.1, seed=0),
        1.4,
        'two-ended passage at 0.7 Å and three physical voids at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_thin_tube_r30/index.md)',
    ),
    (
        'thin_tube_r35',
        lambda: syn.cylinder_tube(16.0, 3.5, 3.0, jitter=0.1, seed=0),
        1.4,
        'two-ended passage at 1.4 Å and four voids at 1.7 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/thin_tube_r35/index.md)',
    ),
    (
        'pathological_patchy_sphere',
        lambda: syn.hollow_sphere_patchy(10.0, 3.0, 0.6, seed=0),
        1.4,
        'one interior region with seven openings at 1.4 Å and four at 2.2 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_patchy_sphere/index.md)',
    ),
    (
        'pathological_mixed_radii_shell',
        lambda: syn.mixed_radii_shell(10.0, 4.3, seed=0),
        1.4,
        'same centers with mixed or uniform radii, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/mixed_radii_shell/index.md)',
    ),
    # second sweep: systematic mechanism coverage
    (
        'pathological_marginal_gate_sphere',
        lambda: syn.hollow_sphere(11.0, 4.2, jitter=0.2, seed=0),
        1.4,
        'probe-dependent disconnection and mouth closure on the frozen shell, '
        'checked in [BenchLab](../../../docs/content/benchlab/synthetic/marginal_gate_sphere/index.md)',
    ),
    (
        'pathological_oblate_void',
        lambda: syn.oblate_void(7.0, 2.0, seed=0),
        1.4,
        'a shallow cut with two separated voids and a full-exclusion control, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/oblate_void/index.md)',
    ),
    (
        'pathological_conical_channel',
        lambda: syn.conical_channel(6.0, 1.5, 16.0, seed=0),
        1.4,
        'tapered tube with one accessible end at all three probes, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/conical_channel/index.md)',
    ),
    (
        'pathological_star_void',
        lambda: syn.star_void(seed=0),
        1.4,
        'four interiors with a blocked origin at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_star_void/index.md)',
    ),
    (
        'pathological_toroidal_void',
        lambda: syn.toroidal_void(seed=0),
        1.4,
        'sampled torus with probe-dependent regions and winding, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/toroidal_void/index.md)',
    ),
    (
        'pathological_pocket_in_pocket',
        lambda: syn.pocket_in_pocket(seed=0),
        1.4,
        'nested well with probe-dependent access and competing cuts in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_pocket_in_pocket/index.md)',
    ),
    (
        'pathological_u_channel',
        lambda: syn.u_channel(seed=0),
        1.4,
        'nominal U-shaped cut with a basal pocket and enclosed void, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/u_channel/index.md)',
    ),
    (
        'pathological_edge_cavity',
        lambda: syn.edge_cavity(seed=0),
        1.4,
        'corner pocket with one opening across up to three hull faces, checked in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/edge_cavity/index.md)',
    ),
    (
        'pathological_packed_blob_loose',
        lambda: syn.packed_blob(12.0, 3.8, seed=0),
        1.4,
        'one channel splits into a pocket and a void between 1.4 and 2 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/pathological_packed_blob_loose/index.md)',
    ),
    (
        'packed_blob_dense',
        lambda: syn.packed_blob(12.0, 3.0, seed=0),
        1.4,
        'one enclosed region at 1.4 Å and complete exclusion at 1.402 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/packed_blob_dense/index.md)',
    ),
    (
        'two_chambers_septum',
        lambda: syn.two_chambers_septum(4.5, 1.0, seed=0),
        1.4,
        'two enclosed chambers separated by a covered section at 1.4 Å in '
        '[BenchLab](../../../docs/content/benchlab/synthetic/two_chambers_septum/index.md)',
    ),
    # --- convexity / protrusion probes (hand-placed; a spike sticks out of a
    #     small base -- a positive/knob feature, not a cavity; no wet family) ---
    (
        'tetrahedron_spike',
        lambda: _argon_points(
            [
                (2.170, 0.000, 0.000),
                (-1.085, 1.880, 0.000),
                (-1.085, -1.880, 0.000),
                (0.000, 0.000, 10.000),
            ]
        ),
        1.4,
        'convexity probe: equilateral triangular base (r=2.17) + a long axial spike '
        'at z=10 (a protrusion/knob, not a cavity); no significant wet family',
    ),
    (
        'tetrahedron_spike_2',
        lambda: _argon_points(
            [
                (0.600, 0.000, 0.000),
                (-1.000, 3.000, 0.000),
                (-1.000, -3.000, 0.000),
                (0.200, 0.000, 10.000),
            ]
        ),
        1.4,
        'convexity probe: narrow elongated base + a slightly off-axis spike at z=10 '
        '(asymmetric protrusion variant); no significant wet family',
    ),
]


def _family_summary(coords, radii, probe_radius):
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        coords, radii, epsilon=1e-7
    )
    topo = network.get_topography(probe_radius=probe_radius, min_size=0)
    domains = topo['raw']['wet_components']
    significant = Counter(
        d['family'].replace('_domain', '')
        for d in domains
        if d['n_resident_nodes'] >= SIGNIFICANT_RESIDENTS
    )
    parts = [f'{count}x {name}' for name, count in sorted(significant.items())] or [
        '(none significant)'
    ]
    n_dry = sum(1 for c in topo['dry']['components'] if c['size'] >= 50)
    if n_dry >= 2:  # interface systems: report dry banks
        parts.append(f'{n_dry} dry bodies')
    return ', '.join(parts)


_DOC_AUTO_OPEN = '<!-- AUTO:build_synthetic_catalog -->'
_DOC_AUTO_CLOSE = '<!-- /AUTO -->'
_DOC_AUTO_RE = re.compile(
    re.escape(_DOC_AUTO_OPEN) + r'.*?' + re.escape(_DOC_AUTO_CLOSE),
    flags=re.DOTALL,
)


def _auto_block(name, n_atoms, probe, note, families):
    """The machine-maintained data header of a per-system doc (between AUTO markers)."""
    return (
        f'{_DOC_AUTO_OPEN}\n'
        f'- **PDB:** `{name}.pdb`\n'
        f'- **Atoms:** {n_atoms} · **Probe:** {probe} Å\n'
        f'- **Expected by construction:** {note}\n'
        f'- **DFND families (significant):** {families}\n'
        f'{_DOC_AUTO_CLOSE}'
    )


def _write_system_doc(output_dir, name, n_atoms, probe, note, families):
    """Per-system markdown (`<name>.md`): what to observe, why, DFND verdict.

    The data header (between the AUTO markers) is regenerated every build; the prose
    below it is authored by hand and **never overwritten**. A missing doc is created
    as a skeleton with TODO prose so coverage stays complete without clobbering.
    """
    path = output_dir / f'{name}.md'
    block = _auto_block(name, n_atoms, probe, note, families)
    if path.exists():
        text = path.read_text()
        if _DOC_AUTO_RE.search(text):
            path.write_text(_DOC_AUTO_RE.sub(lambda _m: block, text, count=1))
        return  # has prose already; only the header was refreshed
    skeleton = (
        f'# {name}\n\n'
        f'{block}\n\n'
        '## What to observe\n\n_TODO_\n\n'
        '## Why\n\n_TODO_\n\n'
        '## DFND verdict\n\n_TODO (does it get this right, or is there an inconsistency?)_\n'
    )
    path.write_text(skeleton)


def build(output_dir=OUTPUT_DIR):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, builder, probe, note in CATALOG:
        built = builder()
        if isinstance(built, syn.SyntheticSystem):
            coords = built.coords
            radii = built.radii
            if name not in PDB_ALIASES:
                built.to_pdb(output_dir / f'{name}.pdb')
        else:
            # Legacy local helpers should be migrated to SyntheticSystem, but keep
            # this path explicit while the catalog is still script-oriented.
            if len(built) == 3:
                coords, radii, elements = built
            else:
                coords, radii = built
                elements = None
            syn.to_pdb(coords, radii, output_dir / f'{name}.pdb', elements=elements)
        if name in PDB_ALIASES:
            original = _SOURCE_PDB_DIR / f'{name}.pdb'
            destination = output_dir / f'{name}.pdb'
            original_bytes = original.read_bytes()
            if original.resolve() != destination.resolve():
                destination.write_bytes(original_bytes)
        families = _family_summary(coords, radii, probe)
        _write_system_doc(output_dir, name, len(coords), probe, note, families)
        rows.append((name, len(coords), probe, note, families))

    _write_readme(output_dir, rows)
    return rows


def _write_readme(
    output_dir: Path, rows: list[tuple[str, int, float, str, str]]
) -> None:
    """Render inventory rows without executing or inventing a characterization."""
    lines = [
        '# DFND Synthetic Benchmark Structures',
        '',
        f'The catalog contains **{len(rows)} entries** of controlled atomic-ball inputs.',
        'Intended shapes and historical expectation notes require independent review;',
        'recorded DFND outputs do not certify physical topology or numerical accuracy.',
        'Dummy **argon** atoms use vdW radius 1.88 A; mixed-radii systems use other',
        'noble gases He/Ne/Kr/Xe to encode radius assignments by element. Generated by',
        '`topomt.dfnd.synthetic`; regenerate this',
        'directory and table with `python devtools/dfnd/build_synthetic_catalog.py`.',
        'Design and the probe-tight wall-spacing rule:',
        '`devguide/DFND/synthetic_benchmarks.md`.',
        '',
        '`pathological_thin_tube` is a historical alias of `pathological_thin_tube_r25`:',
        'their stored coordinates agree exactly, while their PDB encodings differ.',
        'The original alias bytes are preserved; these are not independent geometries.',
        '',
        'DFND tests build with the explicit argon radius (1.88 A) via',
        '`DelaunayFlowNetwork.from_coordinates_and_radii`; these PDBs are for sharing and cross-algorithm',
        'comparison (CASTp/fpocket re-derive radii from the element). The last column',
        'preserves the recorded catalog results. The generator summarizes `local_capacity`',
        f'families with at least {SIGNIFICANT_RESIDENTS} resident nodes. BenchLab links give',
        'the independently checked strict regions and openings of the frozen PDBs.',
        '',
        '| File | Atoms | Probe (A) | Intended study / historical expectation | Recorded DFND families (significant) |',
        '|---|---:|---:|---|---|',
    ]
    for name, n, probe, note, families in rows:
        lines.append(f'| `{name}.pdb` | {n} | {probe} | {note} | {families} |')
    lines.extend(
        [
            '',
            '## Exact-model supplements',
            '',
            '- [Chamber with two offset windows](../../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/index.md) '
            'has a downloadable rational coordinate and radius model in nm.',
        ]
    )
    (output_dir / 'README.md').write_text('\n'.join(lines) + '\n')


if __name__ == '__main__':
    built = build()
    print(f'Wrote {len(built)} PDBs + README to {OUTPUT_DIR}')
    for name, n, probe, note, families in built:
        print(f'  {name:28s} N={n:4d} probe={probe} -> {families}')
