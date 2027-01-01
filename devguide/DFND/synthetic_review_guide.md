# DFND Synthetic Review Guide

Recorded on 2026-05-22. An ordered playbook for reviewing the synthetic systems
one by one — to confirm what DFND gets right and to drive fixes for what it gets
wrong. It ties together the catalog (`topomt/data/synthetic/`), the generators
(`topomt/dfnd/synthetic.py`) and the tests. Every catalogued system has a row.

The tables preserve the earlier native observations. The frozen
[deep well](../../docs/content/benchlab/synthetic/deep_narrow_well/index.md)
and [long pore](../../docs/content/benchlab/synthetic/long_pore/index.md) have
new independently checked strict profiles at 1.4 Å.
The [lattice slab](../../docs/content/benchlab/synthetic/flat_slab/index.md)
and [catalog U-shaped cut](../../docs/content/benchlab/synthetic/u_channel/index.md)
also have checked counts for their actual sampled geometries. A separate
[open U control](../../docs/content/benchlab/synthetic/open_u_channel/index.md)
tests two openings on one plane.

## How to run a case

```python
from topomt.dfnd import synthetic as syn
from topomt.dfnd.graph import DelaunayFlowNetwork
system = syn.<generator>(...)                       # or read the .pdb
coords, radii = system.as_arrays()
net = DelaunayFlowNetwork.from_coordinates_and_radii(coords, radii, epsilon=1e-7)
topo = net.get_topography(probe_radius=<probe>, min_size=0)
components = topo['raw']['wet_components']           # wet features
dry = topo['dry']['components']                       # dry banks (interfaces)
```

Conventions used throughout:
- **significant** component = `n_resident_nodes >= 5` (filters sub-probe texture).
- **dominant** component = the one with the most resident nodes.
- families: `void` (0 mouths), `pocket` (1), `channel`/channel (>=2),
  `surface_concavity` (1 mouth, no residence).
- The PDBs are dummy **argon** (1.88 Å); mixed-radii PDBs use other noble gases
  (radius encoded by element). Build/refresh with
  `python devtools/dfnd/build_synthetic_catalog.py`.

Tests that pin each behaviour:
`tests/test_dfnd_synthetic_benchmarks.py`, `tests/test_dfnd_interface_features.py`,
`tests/test_dfnd_pathological.py`. Failure mechanisms are described in
[`pathological_systems.md`](pathological_systems.md); interfaces in
[`interfaces.md`](interfaces.md).

## Recommended review order

1. **Phase 1 — success battery**: confirm DFND still recovers known-good shapes.
2. **Phase 2 — interfaces & adversarial-but-handled**: the harder cases DFND
   already passes.
3. **Phase 3 — pathological (the work)**: grouped by the four diseases; fix a
   disease, then re-run all of its rows.
4. **Phase 4 — robustness regressions**: must stay green after any change.

Each table is `PDB | case (what it is) | probe | check | expected`.

---

## Phase 1 — Success battery (expected to PASS)

| PDB | case | probe | check | expected |
|---|---|---|---|---|
| [`argon_cube`](../../docs/content/benchlab/synthetic/argon_cube/index.md) | eight argon centers on a cube | 1.3, 1.4, 1.4005, 1.4006 | analytic cavity closure on the frozen PDB | one `Void` through 1.4005 Å. Full exclusion and six dry tetrahedra at 1.4006 Å. |
| `tetrahedron_void` | minimal 4-atom cell | 1.4 | runs; sanity | runs; no significant component |
| `hollow_sphere_void` | sealed Fibonacci sphere | 1.4 | family, links, volume | 1 void, 0 links, 1000<vol<5000 |
| `hollow_sphere_pocket` | sphere with one polar cap removed | 1.4 | family, links | 1 pocket, 1 mouth |
| `hollow_sphere_leaky` | sphere whose wall leaks small probes | 1.0 & 1.8 | probe sweep | 1.0 leaks (0 voids); 1.8 sealed (>=1 void) |
| `straight_tube_wide_sparse` | open cylinder | 1.4 | dominant family, mouths | channel, >=2 mouths |
| `dumbbell` | two chambers + throat | 1.4 & 2.2 | significant voids | 1 void @1.4, 2 @2.2 (volume != connectivity) |
| [`solid_ball_control`](../../docs/content/benchlab/synthetic/solid_ball_control/index.md) | filled ball | 1.0 & 1.4 | interstice occupancy and dry exclusion | 26 `Void` features and one `Pocket` at 1.0 Å. Full exclusion at 1.4 Å. |
| [`blind_well_d6_r6`](../../docs/content/benchlab/synthetic/blind_well_d6_r6/index.md) | shallow bored well | 1.4 & 2.2 | sampled depth and opening ownership | one `Pocket` at 1.4 Å and two `Pocket` features at 2.2 Å |
| `blind_well_d8_r6` | deep bored well | 1.4 | dominant family | 1 pocket |
| `blind_well_d12_r6` | very deep bored well | 1.4 | dominant family | 1 pocket |
| `slab_pore_r4_t6` | pore through a slab | 1.4 | dominant family | 1 channel, >=2 mouths |
| [`two_voids_gap14`](../../docs/content/benchlab/synthetic/two_voids_gap14/index.md) | two hollow shells with a gap | 1.4 & 2.2 | chamber separation and gap access | two closed interiors and a separate one-mouth `Pocket` at both radii |
| `surface_bowl_shallow_d2` | shallow surface dent | 1.4 | family, texture | no void; >=1 pocket + small texture pockets |
| `surface_bowl_deep_d6` | deeper bowl | 1.4 | family, texture | no void; dominant pocket + texture pockets |
| [`surface_groove`](../../docs/content/benchlab/synthetic/surface_groove/index.md) | longitudinal trench in a slab | 1.4 & 2.2 | axial route and upward access | one `Pocket` with one upper `Mouth` and a certified 16 Å longitudinal route at both radii |
| `branched_tube_y` | Y junction of three tubes | 1.4 | dominant family, mouths | 1 channel, 3 mouths |
| [`nested_spheres`](../../docs/content/benchlab/synthetic/nested_spheres/index.md) | concentric sampled shells | 1.4 & 2.2 | core and intershell region membership across probes | two `Void` features at 1.4 Å. At 2.2 Å the core survives and the gap divides into 69 closed regions. |
| [`curved_tube_120`](../../docs/content/benchlab/synthetic/curved_tube_120/index.md) | bent tube (120° arc) | 1.4 | region and mouth ownership | one two-mouth channel and a separate pocket in the checked strict graph |
| [`flask_neck_narrow`](../../docs/content/benchlab/synthetic/flask_neck_narrow/index.md) | chamber + narrow neck | 1.4 | chamber escape | A covered surface encloses the center. DFND registers the chamber as a `Void` and five additional exterior pockets. |
| [`flask_neck_wide`](../../docs/content/benchlab/synthetic/flask_neck_wide/index.md) | chamber + wide neck | 1.4 | chamber escape | A free axial path reaches the checked hull. Both native backends return one `Pocket` with one `Mouth`. |
| [`two_openings_pinhole`](../../docs/content/benchlab/synthetic/two_openings_pinhole/index.md) | shell with caps of different sizes | 1.0 & 1.4 | physical clearance and opening ownership | two mouths in one `Channel` at 1.0 Å, including an off-axis exit near the small cap. One `Pocket` at 1.4 Å. |
| `two_openings_open` | sphere, two real openings | 1.4 | dominant family | channel, >=2 mouths |
| [`asymmetric_dumbbell`](../../docs/content/benchlab/synthetic/asymmetric_dumbbell/index.md) | unequal chambers and an offset throat | 1.4 & 2.2 | center-to-center connection and region membership | certified detour within one `Void` at 1.4 Å. The larger probe fits in each of two isolated `Void` regions. |
| [`swiss_cheese_percolating`](../../docs/content/benchlab/synthetic/swiss_cheese_percolating/index.md) | block of overlapping nominal spherical cuts | 1.4 & 2.2 | cavity connectivity and hull openings | all 27 centers in one checked region at both radii, with 92 or six openings |
| [`swiss_cheese_sparse`](../../docs/content/benchlab/synthetic/swiss_cheese_sparse/index.md) | 27 nominal cuts | 1.4 | separation and exit ownership | one nine-opening channel, one pocket and one void |
| [`void_with_island`](../../docs/content/benchlab/synthetic/void_with_island/index.md) | hollow sphere with a central solid island | 1.4 & 2.2 | connected free regions and blocked chord | one `Void` at each probe, with a certified detour at 1.4 Å |
| [`helical_tube`](../../docs/content/benchlab/synthetic/helical_tube/index.md) | sampled helical tube | 1.4 & 2.2 | certified end routes, turn chords and opening ownership | end-to-end passage at both probes. A separate `Pocket` and `Void` coexist with the channel at 2.2 Å. |
| [`onion_shells_3`](../../docs/content/benchlab/synthetic/onion_shells_3/index.md) | three concentric walls | 1.4 | separation within each gap | one core and four plus three interlayer voids |

---

## Phase 2 — Interfaces and adversarial cases

| PDB | case | probe | check | expected |
|---|---|---|---|---|
| [Fused blocks](../../docs/content/benchlab/synthetic/two_blocks_fused/index.md) | two blocks, narrow gap | 1.4 | dry bank and participants | full exclusion in one bank spanning both participants |
| [Intermediate gap](../../docs/content/benchlab/synthetic/two_blocks_interface/index.md) | two blocks with a dry bridge | 1.4 | dry bank, apertures and lining | one dry bank and a 15-opening channel with 25 wall atoms from each participant |
| [Cropped slabs](../../docs/content/benchlab/synthetic/two_blocks_interface_slabs/index.md) | retain two x layers per block | 1.4 | matching wet incidence and dry change | two dry banks and a 15-opening channel |
| [Wide gap](../../docs/content/benchlab/synthetic/two_blocks_interface_wide_gap/index.md) | two blocks with a free midplane | 1.4 | dry separation and access | two dry banks and one connected opening around the gap |
| [Three blocks](../../docs/content/benchlab/synthetic/three_blocks_interface/index.md) | three blocks in a row | 1.4 | dry banks and wall membership | three banks and two pockets each lined by one adjacent pair |
| [Buried cavity](../../docs/content/benchlab/synthetic/interface_pocket/index.md) | cavity carved at the contact plane | 1.4 | family and exact wall attribution | one void with 24 wall atoms from each participant |
| [Open cavity](../../docs/content/benchlab/synthetic/interface_pocket_open/index.md) | cavity with an upper cut | 1.4 | family and exact wall attribution | one pocket with 26 wall atoms from each participant |
| [`three_body_junction`](../../docs/content/benchlab/synthetic/three_body_junction/index.md) | three blocks around a carved junction | 1.4 & 2.2 | source wall contacts and hull incidence | central region with contacts from three source blocks at both probes. Its opening count changes from ten to one. |
| `sliver_sheet` | flat near-coplanar sheet | 1.4 | adversarial (alpha-shape trap) | no void, no significant channel (no false tunnel) |
| `pocket_intruder_open` | sphere with a 3-atom wall mouth | 1.4 | family | dominant pocket |
| `pocket_intruder_sealed` | same + one atom in the mouth | 1.4 | family | dominant void (4th-atom intrusion seals it) |
| [`flask_cryptic`](../../docs/content/benchlab/synthetic/flask_cryptic/index.md) | gated chamber | 1.4 & 1.0 | probe sweep | the region containing the center changes from `Void` to `Pocket` at the smaller probe |
| [`rough_surface`](../../docs/content/benchlab/synthetic/rough_surface/index.md) | rough upper layer over a lattice | 1.4 & 2.2 | backing-layer interstices and surface access | 28 `Void` and eight `Pocket` features at 1.4 Å. Full exclusion at 2.2 Å. |

Interface body labels: use `topomt.dfnd.interfaces.annotate_interfaces`. The
native (dry-component) route only resolves bodies when a wet layer separates them
(`two_blocks_interface`); tightly fused cases (`interface_pocket`) need explicit
labels.

---

## Phase 3 — Historical pathological observations

The tables record early observations and the original geometric targets.
The linked BenchLab units give the independently checked outcomes for any
profiles already revisited.

### Disease 1 — Fragile single-scale segmentation (priority #1)
| PDB | case | probe | historical observation | original target |
|---|---|---|---|---|
| [`pathological_deep_narrow_well`](../../docs/content/benchlab/synthetic/deep_narrow_well/index.md) | deep narrow blind well | 1.4 | >=3 stacked pockets | 1 pocket |
| [`pathological_long_pore`](../../docs/content/benchlab/synthetic/long_pore/index.md) | long thin through-pore | 1.4 | 0 channels, >=2 pockets | 1 channel |
| [`pathological_thin_tube_r20`](../../docs/content/benchlab/synthetic/pathological_thin_tube_r20/index.md) | tube, radius 2.0 | 1.4 | nothing significant | The original target was one channel. The exact input excludes the probe at 1.4 Å. At 0.05 Å it has three regions with 21 hull openings. |
| [`pathological_thin_tube_r25`](../../docs/content/benchlab/synthetic/pathological_thin_tube_r25/index.md) | tube, radius 2.5 | 1.4 | pockets, 0 channels | original target was one channel. The exact PDB reference gives full exclusion at 1.4 Å and a through-path at 0.5 Å. |
| [`pathological_thin_tube_r30`](../../docs/content/benchlab/synthetic/pathological_thin_tube_r30/index.md) | tube, radius 3.0 | 1.4 | a void interpreted as spurious | The exact input has three enclosed regions at 1.4 Å and a two-ended passage at 0.7 Å. |
| [`pathological_oblate_void`](../../docs/content/benchlab/synthetic/oblate_void/index.md) | intended disk-shaped cut | 1.4 | 2 voids | 1 void |
| [`pathological_conical_channel`](../../docs/content/benchlab/synthetic/conical_channel/index.md) | tapering tube intended to have two exits | 1.4 | several pockets | 1 channel |
| [`pathological_star_void`](../../docs/content/benchlab/synthetic/pathological_star_void/index.md) | five-arm cut | 1.4 | historical dominant pocket | four enclosed regions with a blocked origin on the frozen input |
| [`pathological_toroidal_void`](../../docs/content/benchlab/synthetic/toroidal_void/index.md) | cut intended to leave a sealed toroidal lumen | 1.4 | 2 significant voids | verify the actual regional partition and winding |
| `pathological_pocket_in_pocket` | bowl with a deeper well in its floor | 1.4 | >=4 flat pockets | ~2 nested (hierarchy) |
| [`pathological_u_channel`](../../docs/content/benchlab/synthetic/u_channel/index.md) | U-shaped cut intended to have two upper mouths | 1.4 | 0 channels and a void | 1 channel |
| [`pathological_edge_cavity`](../../docs/content/benchlab/synthetic/edge_cavity/index.md) | bowl at a block corner | 1.4 | >=3 pockets | 1 pocket |

Likely fix: probe-sweep persistence + watershed merging of shallow basins.

### Disease 2 — Dependence on sampling / packing, not geometry
| PDB | case | probe | historical observation | original target |
|---|---|---|---|---|
| [`pathological_flat_slab`](../../docs/content/benchlab/synthetic/flat_slab/index.md) | flat slab (spacing 4.0) | 1.4 | >=1 void | 0 cavities |
| [`pathological_parallel_plates`](../../docs/content/benchlab/synthetic/parallel_plates/index.md) | two sampled plates with a nominal gap | 1.4 | several enclosed voids | open slot |
| [Regular lattice](../../docs/content/benchlab/synthetic/pathological_perfect_cube/index.md) and [displaced lattice](../../docs/content/benchlab/synthetic/pathological_jittered_cube/index.md) | three sampled cubic walls | 0.4 / 1.4 | different family counts at 1.4 Å | The strict partitions match their references at both probes. At 0.4 Å the 49 openings correspond and the catalog changes from `Percolating` to `Channel`. |
| `pathological_undersampled_sphere` | sphere, sparse wall (spacing 4.6) | 1.4 | channel | void |
| [`pathological_patchy_sphere`](../../docs/content/benchlab/synthetic/pathological_patchy_sphere/index.md) | sampled shell, one hemisphere sparse | 1.4 | open (channel) | original target was a `Void`. The exact frozen input has a connected interior and seven openings at 1.4 Å. |
| [`pathological_packed_blob_loose`](../../docs/content/benchlab/synthetic/pathological_packed_blob_loose/index.md) | minimum separation 3.8 Å | 1.4 and 2.0 | ≥5 historical significant features at 1.4 Å | 31 strict parents then four, including a verified split |

Also a property check (no single PDB): sweeping `hollow_sphere` wall spacing at
fixed probe reclassifies the same cavity void→pocket→channel. Fix direction: the
gate should reason about the implied surface, not the bare Delaunay face.

### Disease 3 — Numerical / threshold instability
| PDB / system | case | probe | current (wrong) | ideal |
|---|---|---|---|---|
| [`pathological_marginal_gate_sphere`](../../docs/content/benchlab/synthetic/marginal_gate_sphere/index.md) | wall gate at the probe threshold | 1.4 (8 seeds) | void/pocket/channel across different inputs | verify the closure and ownership on each frozen input |
| [`argon_cube`](../../docs/content/benchlab/synthetic/argon_cube/index.md) | construction-sized probe after PDB coordinate rounding | 1.4 | original notes used tangency or emptiness at 1.4 Å | the rounded PDB gives one `Void` at 1.4 Å and closes above 1.4005 Å |
| marginal residence (`tetrahedron` edge 5.4) | R_residence ≈ probe | 1.4 (10 seeds) | resident in 6/10 seeds | all-or-nothing |
| non-monotone probe (`dumbbell`) | feature count vs probe | 1.4 vs 2.0 | 2 then 5 significant (more at bigger probe) | non-increasing |

Fix direction: explicit degeneracy handling (SoS / consistent tie-break) and a
documented tolerance band around the threshold instead of a hard `>=`.

### Disease 4 — Quantification, radius model, bodies, topology
| PDB / system | case | probe | current (wrong) | ideal |
|---|---|---|---|---|
| [`pathological_mixed_radii_shell`](../../docs/content/benchlab/synthetic/mixed_radii_shell/index.md) | mixed-radii and argon walls on the same centers | 1.4 | different families in the local gate study | preserve the independently checked connectivity for each radius assignment |
| [`pathological_two_balls`](../../docs/content/benchlab/synthetic/pathological_two_balls/index.md) | two convex balls with a gap | 1.4 | inter-body pocket considered spurious | the common center hull has one free region with one connected opening. A body-specific query changes the observation domain. |
| volume accuracy (`hollow_sphere_void`) | void volume vs analytic | 1.4 | estimate ~+40% vs analytic | within a few % |
| isolated outlier (`hollow_sphere` + far atom) | one atom 100 Å away | 1.4 | adds a phantom component | unchanged |
| [`void_with_island`](../../docs/content/benchlab/synthetic/void_with_island/index.md) | enclosed passage around a solid inclusion | 1.4 | early notes proposed tracking a handle | the current study certifies a detour around the obstacle and one enclosed region |

---

## Phase 4 — Robustness regressions (must stay PASS after any change)

| PDB / system | case | probe | expected |
|---|---|---|---|
| [`packed_blob_dense`](../../docs/content/benchlab/synthetic/packed_blob_dense/index.md) | minimum separation 3.0 Å | 1.4 and 1.402 | one enclosed region then no remaining free position |
| [`two_chambers_septum`](../../docs/content/benchlab/synthetic/two_chambers_septum/index.md) | two cuts across a nominal 1 Å septum | 1.4 | two sealed chambers and a covered dividing plane |
| [`thin_tube_r35`](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md) | tube, radius 3.5 | 1.4 / 1.7 | One end-to-end channel at 1.4 Å and four enclosed regions at 1.7 Å |
| epsilon stability (`hollow_sphere_leaky`) | tolerance sweep | 1.4 | same family for epsilon 1e-9 … 1e-2 |
| extreme probes (`hollow_sphere_void`) | very large probe | 5.0 / 8.0 | void at 5.0; clean empty at 8.0 |

---

## Working a fix

1. Pick a disease in Phase 3. Run all its rows, reproduce the current behaviour.
2. Make the change (e.g. persistence merging for Disease 1).
3. Re-run that disease's rows: tests asserting the *wrong* behaviour will now
   fail — **update them to the corrected expectation** and move the row's "ideal"
   into "expected".
4. Re-run phases 1, 2 and 4, including the verified single-node void
   and loss of fit on `packed_blob_dense`. Keep the legacy size filter separate.
5. Note the change in [`pathological_systems.md`](pathological_systems.md).

Coverage note: every catalogued PDB appears in exactly one Phase 1/2/3/4 row;
property-based checks that are not a single PDB (probe/seed/epsilon sweeps,
volume, outlier) are listed inline in the relevant disease.

Naming maintenance — 2026-11-10 (#182): current resource paths use descriptive straight-tube identifiers; historical observations retain their original scope and are not new physical qualification.
