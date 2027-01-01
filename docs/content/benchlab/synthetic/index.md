# Synthetic systems

This collection is the synthetic section of [Topography BenchLab](../index.md).
It provides a public, reproducible laboratory for learning how DFND
describes molecular topography. Each study unit combines an explained geometric
input, independent reference checks, visual observations and eligible
comparisons with original third-party tools. It is the seed of a future benchmark
annex to the TopoMT documentation. It also guides development of DFND through
progressively characterized synthetic systems before molecular benchmarks.

Each system is a named study unit, with versioned inputs and observations.
Scientific groups and reading order can evolve as new systems are added.
The publication target is a collection that can live inside the documentation
or become a standalone study site using the same reviewed case sources.

The regular tetrahedron and the six-carbon separated gates isolate residence,
face crossing and continuous passage. The near-planar sheet tests when a thin
atomic layer supports separate through-passages. A sampled shell and its opening
variant test access through a wall. Two straight atomic tubes and a two-chamber
dumbbell test longer paths and constrictions.
The [five spherical walls](shell_comparison.md) separate the last escape
from the loss of all interior space. One of the openings splits as the
probe grows.
The [six studies of disconnected interiors](layer_comparison.md)
show how to follow a channel into two different topographic features
and check whether a single wet node can represent a real void.
The [nine relief and interface studies](relief_and_interface_comparison.md)
check when a tetrahedral tip can be measured, where a dry bridge
coexists with wet passage and which blocks contribute to a cavity wall.
The [strict tube comparison](tube_reference_comparison.md) checks all
six probe settings against the independent references. The older
`local_capacity` observations have separate limits on boundary
resolution and interpreting local candidates.
These studies do not
establish general biological accuracy or uniform precision for every numerical
setting. The later [volume study](volume_measurements.md) qualifies declared
finite supports and uncertainties. Development
resumed on 2026-11-07, guided by characterization of each synthetic case and its
necessary variants. Protein studies follow completion of that synthetic phase.

```{toctree}
:maxdepth: 1

regular_tetrahedron/index
tetrahedron_void/index
separated_gates/index
dry_cap_and_buried_core/index
fused_bank_participants/index
contact_only_interface/index
planar_interface_patch/index
local_polygonal_interface/index
parallel_passages/index
twin_hexagonal_pores/index
sliver_sheet/index
Edge intervals and tetrahedron connectivity <isolated_tetrahedron_connectivity>
closed_shell/index
shell_with_opening/index
pocket_intruder/index
straight_tube_narrow_dense/index
straight_tube_wide_sparse/index
square_window_passage/index
deep_narrow_well/index
long_pore/index
flat_slab/index
slab_pore_r4_t6/index
branched_tube_y/index
unequal_arm_junction/index
matched_lattice_bend/index
junction_with_narrow_arm/index
four_arm_crossing/index
chamber_with_four_windows/index
chamber_with_two_offset_windows/index
chamber_with_serial_necks/index
chamber_with_asymmetric_necks/index
chamber_with_adjacent_necks/index
chamber_with_shifted_neck_plane/index
chamber_with_short_arm/index
chamber_with_tapered_arm/index
chamber_with_taper_and_local_neck/index
chamber_with_nearby_tight_neck/index
chamber_with_two_internal_necks/index
chamber_with_wide_window_and_distal_neck/index
chamber_with_laterally_offset_window/index
chamber_with_staggered_arm_closures/index
paired_channel_junctions/index
channel_with_blind_side_arm/index
channel_with_wide_blind_side_arm/index
channel_with_rejoining_side_arm/index
u_channel/index
open_u_channel/index
conical_channel/index
mixed_radii_shell/index
marginal_gate_sphere/index
edge_cavity/index
toroidal_void/index
curved_tube_120/index
parallel_plates/index
oblate_void/index
flask_cryptic/index
flask_neck_narrow/index
flask_neck_wide/index
swiss_cheese_percolating/index
argon_cube/index
simple_cubic_lattice/index
pathological_perfect_cube/index
pathological_jittered_cube/index
asymmetric_dumbbell/index
shell_comparison
hollow_sphere_void/index
hollow_sphere_pocket/index
hollow_sphere_leaky/index
pathological_undersampled_sphere/index
two_openings_open/index
layer_comparison
onion_shells_3/index
pathological_star_void/index
two_chambers_septum/index
swiss_cheese_sparse/index
packed_blob_dense/index
pathological_packed_blob_loose/index
relief_and_interface_comparison
tetrahedron_spike/index
tetrahedron_spike_2/index
two_blocks_fused/index
two_blocks_interface/index
two_blocks_interface_slabs/index
two_blocks_interface_wide_gap/index
three_blocks_interface/index
interface_pocket/index
interface_pocket_open/index
two_openings_pinhole/index
void_with_island/index
surface_depressions_with_interior_bypass/index
trench_and_recess/index
slotted_trench/index
surface_shelf_to_core/index
surface_bowl_shallow_d2/index
surface_bowl_deep_d6/index
surface_groove/index
surface_funnel/index
surface_cleft/index
pathological_pocket_in_pocket/index
partly_covered_groove/index
curved_groove/index
bent_trench_width/index
tapered_oblique_trench/index
wet_morphology_controls/index
deep_bent_depression/index
pathological_thin_tube_r20/index
pathological_thin_tube_r25/index
pathological_thin_tube_r30/index
thin_tube_r35/index
pathological_two_balls/index
blind_well_d6_r6/index
blind_well_d8_r6/index
blind_well_d12_r6/index
matched_well_collar/index
pathological_patchy_sphere/index
nested_spheres/index
solid_ball_control/index
rough_surface/index
two_voids_gap14/index
three_body_junction/index
helical_tube/index
dumbbell/index
two_chamber_tube/index
chamber_with_unequal_necks/index
local_exits_and_walls
wet_feature_baseline
public_projection_audit
DFND and the independent reference on the tubes <tube_reference_comparison>
Strict concavity checks <strict_concavities>
Joint six-case review <six_case_review>
Reference-validator results and resources <reference_validator_report>
Public Topography receiving <public_topography>
Supports and robustness <public_support_and_robustness>
Comparison disposition <comparison_disposition>
Three-case acceptance <three_case_disposition>
Origin-access transition brackets <origin_access_brackets>
Volume definitions and precision <volume_measurements>
```

## What each study explains

| Case | Scientific question | Reference and study status |
| --- | --- | --- |
| [Regular tetrahedron](regular_tetrahedron/index.md) | How do residence and face transit differ as the probe grows? | Separate executed system, DFND and original-comparison notebooks; atomic-model audit and distinct failure states. |
| [Four argon atoms](tetrahedron_void/index.md) | When do the four openings close? | Analytic face and center limits for the wider tetrahedron. |
| [Separated gates](separated_gates/index.md) | Can a probe travel between two permeable faces of one tetrahedron? | Six carbons, an analytic passage threshold, exact gate-to-gate checks and local provider results. |
| [Dry cap and buried core](dry_cap_and_buried_core/index.md) | Can dry contact and a reference plane distinguish a protruding cap from a buried cell in the same bank? | Exact coverage, dry face links, clipped relief volume and a buried-cell control. |
| [Two molecular participants in one dry bank](fused_bank_participants/index.md) | Which chains contribute to a localized pocket wall when there is one dry bank? | Captured MolSysMT selections, independently checked wall support and source-bound replay. |
| [Contact-only interface](contact_only_interface/index.md) | Can two participants meet a contact criterion with no wet feature? | Three captured frames at and around a distance threshold, exact pair evidence and complete dry-hull coverage. |
| [Participant-facing planar patch](planar_interface_patch/index.md) | When does an area criterion differ from an atom-pair criterion? | Exact rectangular overlap, DFND dry slices, line and point controls, and a declared association with a negative assessment. |
| [Local polygonal interface](local_polygonal_interface/index.md) | Can two triangular footprints form a dry interface inside a capture with wet regions? | Exact overlap, spectator roles, shared-face incidence and paired wet-carrier controls. |
| [Parallel passages](parallel_passages/index.md) | Can two separate passages traverse the same tetrahedra through three repeats? | A 16-carbon PDB, two verified end-to-end paths and a comparison with the finite DFND graph. |
| [Twin hexagonal pores](twin_hexagonal_pores/index.md) | Does enclosing those passages in six-sided walls preserve the DFND connection? | The two physical pores each have two mouths. Their midpoints belong to distinct DFND channels. |
| [Near-planar argon sheet](sliver_sheet/index.md) | Does a thin sheet have separate passages at a small probe and no openings at a larger probe? | Exact region and opening references, public mouth ownership and dry-graph preservation. |
| [Sampled closed shell](closed_shell/index.md) | How does access to the same sampled wall change with probe size? | Separate executed system/native notebooks; independent access, enclosure and finite-hull exclusion controls. Historical original-provider evidence is retained. |
| [Shell with an opening](shell_with_opening/index.md) | Does deleting a cap change access at the same probe, and where are the exterior contacts? | Separate executed system/native notebooks; exact parent subset, independent ray/enclosure/exclusion controls and mapped contacts. Original comparisons remain planned. |
| [An atom at a pocket mouth](pocket_intruder/index.md) | Can two face patches form one mouth, and can one added atom close it? | Exact paired connectivity and enclosure references with a checked `Pocket` to `Void` transition. |
| [Narrow straight tube, dense sampling](straight_tube_narrow_dense/index.md) | Can a bent passage remain open after its straight axis is blocked? | The strict graph connects two ends at 1.2 and 1.4 Å. At 2.5 Å the finite hull excludes the probe. |
| [Wide straight tube, sparse sampling](straight_tube_wide_sparse/index.md) | Can a sparsely sampled wall retain two physical ends and a clear passage at the same probe sizes? | The strict graph connects two ends at 1.4 and 2.5 Å. At 5 Å the finite hull excludes the probe. |
| [Deep narrow well](deep_narrow_well/index.md) | Does a deep blind concavity stay connected up to its mouth? | Complete exact hull reference and a checked public `Pocket` with one `Mouth`. |
| [From a square window to a passage](square_window_passage/index.md) | Where does an entrance become enclosed as the walls grow? | Nine profiles with fixed ends, checked lateral exits and two tetrahedra containing three regions each. |
| [Long pore through a slab](long_pore/index.md) | Does a narrow pore connect the two ends of a slab? | Complete exact hull reference and a checked public `Channel` with two `Mouth` children. |
| [Argon lattice slab](flat_slab/index.md) | Can the probe occupy enclosed gaps between atoms on a flat slab? | Twenty-five exact enclosed regions at 1.4 Å and complete exclusion at 2.2 Å. |
| [Three-arm tube junction](branched_tube_y/index.md) | Do the three arms stay connected, and can their openings locate the fork? | Three checked exits at both probes. At 2.4 Å compare the [hop estimate](branched_tube_y/junction.ipynb) with the [probability of each exit](branched_tube_y/first_exit.ipynb). Six neighboring pockets disappear. |
| [Unequal-arm junction](unequal_arm_junction/index.md) and [matched bend](matched_lattice_bend/index.md) | Where do three unequal arms meet? | The thinned graph cuts have less spatial error against the reference voxel. Connected section cuts contain the voxel and more of the arms. |
| [Constriction in one arm](junction_with_narrow_arm/index.md) | Does narrowing one arm move the inferred junction? | The original cut and three cap planes persist while the west arm acquires a much smaller section. |
| [Four-arm crossing](four_arm_crossing/index.md) | Can four complete mouths be assigned to a single local junction? | The independent atomic reference and the measured graph cut separate the four terminal arms at one crossing. |
| [Chamber behind four windows](chamber_with_four_windows/index.md) | Which void survives at a junction, and where does the open chamber end? | [Following the void](chamber_with_four_windows/lineage.md) recovers its central footprint. [Moving a neck or its mouth](chamber_with_four_windows/neck_controls.md) tests how two four-mouth distance rules delimit the chamber. |
| [Chamber with two offset windows](chamber_with_two_offset_windows/index.md) | Does closure order recover the open boundary when two opposite apertures move? | Both backends recover the independently checked sealed lineage. The frozen adaptive rule misses three interior regions on the open cut. |
| [Through-pore in a sampled slab](slab_pore_r4_t6/index.md) | Can a probe cross the original catalogue slab through a single pore? | One independently verified through-path with two distinct ends at 1.4 Å. Both backends agree on one public `Channel` with two `Mouth` children. |
| [Two nearby junctions](paired_channel_junctions/index.md) | Can four mouths belong to two local forks? | Two degree-three junctions with the correct arms and one inner corridor are resolved at two detour widths. The bands merge at larger widths. |
| [Channel with a blind side arm](channel_with_blind_side_arm/index.md) | Must a probe return through the same window to leave the arm? | Closing the sole interior window leaves the distal point in a void. On the original DFN, 20 side regions attach to a single through-route region. |
| [Side arm that rejoins the channel](channel_with_rejoining_side_arm/index.md) | Can an uphill trap lie in a true return passage? | A one-atom change opens a second window and a checked circuit. All six distal regions occur on simple through routes and none can exit under either uphill orientation. |
| [Blind side arm with a wide window](channel_with_wide_blind_side_arm/index.md) | Can a simple mouth-to-mouth route visit a physically blind arm? | Two region-disjoint paths traverse one certified interior window. All 63 wet regions belong to simple through routes. |
| [Catalog U-shaped cut](u_channel/index.md) | Where does the probe actually enter the historical U-shaped input? | One basal opening, one pocket and one enclosed region. |
| [Open U-shaped channel](open_u_channel/index.md) | Can two mouths on one hull plane attach to one channel? | One connected region with two distinct openings at the top of a 104-atom lattice. |
| [Tapered tube](conical_channel/index.md) | How far can the probe advance along a progressively narrower tube? | Three checked profiles show decreasing axial reach from the wide entrance and an enclosed region at the two smaller probes. |
| [Shell with mixed atomic radii](mixed_radii_shell/index.md) | Can radii alone change the number of openings in a wall? | The same 68 centers give four or one openings at 1.4 Å when the radii are changed. |
| [Shell near an opening threshold](marginal_gate_sphere/index.md) | Does the interior disconnect before an opening disappears? | The shell progresses from one two-mouth channel to two pockets and then to one pocket. |
| [Corner cavity](edge_cavity/index.md) | Can one mouth cross an edge of the center hull? | One pocket whose connected opening covers one or three hull faces depending on the probe. |
| [Toroidal cavity control](toroidal_void/index.md) | Can a probe complete a circuit around a solid core? | One of 89 enclosed regions contains a certified loop at 0.53 Å. A covered half-plane rules out that winding at 1.4 Å. |
| [Bent tube](curved_tube_120/index.md) | Can the probe traverse a bend when the chord between the entrances is blocked? | Ten clear segments connect the ends at 1.4 Å. At 3.0 Å the surviving mouths belong to different pockets. |
| [Parallel plates](parallel_plates/index.md) | When does the gap between two sampled plates remain connected? | A free midplane spans the central region with 63 openings at 0.3 Å. At 1.4 Å the reference finds 21 enclosed regions. |
| [Flattened cavity](oblate_void/index.md) | Does the sampled shallow chamber form a connected slit? | Two independently separated voids at 1.4 Å give way to complete exclusion at 2.2 Å. |
| [Cryptic chamber](flask_cryptic/index.md) | Can the probe reach a narrow neck when the axial segment is blocked? | A checked detour connects the chamber to its mouth at 1.0 Å. The chamber is sealed at 1.4 Å. |
| [Flask with a narrow neck](flask_neck_narrow/index.md) | Does the original catalogue neck seal the chamber at 1.4 Å? | A verified covered surface encloses the center, which belongs to a public `Void`. |
| [Flask with a wide neck](flask_neck_wide/index.md) | Does the wider neck connect the chamber to the exterior at 1.4 Å? | A certified axial segment reaches the hull. The public chamber is a `Pocket` with one `Mouth`. |
| [Percolating cavities](swiss_cheese_percolating/index.md) | Can a network of chambers stay connected as exterior openings close? | All 27 nominal chamber centers remain connected as the openings fall from 92 to six. |
| [Argon cube](argon_cube/index.md) | Where does the enclosed cavity disappear on the frozen input? | The exact closure lies between 1.4005 and 1.4006 Å. Both backends resolve the bracket. |
| [Asymmetric dumbbell](asymmetric_dumbbell/index.md) | Can a probe cross an offset throat when the axial segment is blocked? | An exact detour joins the two chamber centers at 1.4 Å. The centers belong to separate voids at 2.2 Å. |
| [Two chambers with terminal mouths](two_chamber_tube/index.md) | Can each chamber reach its own exit before the interior passage opens? | A twelve-ball model gives separate analytic thresholds for reaching the ends and traversing the central throat. |
| [Dense spherical wall](hollow_sphere_void/index.md) | Can a larger probe find more openings? | One opening splits while all three free face patches remain present. At 1.4 Å the interior is sealed. |
| [One polar cap](hollow_sphere_pocket/index.md) | Can a larger probe still fit after the last exit closes? | The pocket closes near 3.57622 Å. A void survives until about 7.91640 Å. |
| [Shell with 77 leaks](hollow_sphere_leaky/index.md) | How do many openings communicate with one interior? | The four exits at 1.4 Å come from three of the 77 openings at 1.0 Å. |
| [Sparse spherical wall](pathological_undersampled_sphere/index.md) | Does reducing wall sampling change access? | The 59-site sphere has three exits where the 103-site sphere is closed. |
| [Two polar caps](two_openings_open/index.md) | Which exit closes first? | The 25° and 35° caps close in turn. The same interior changes from channel to pocket to void. |
| [Three concentric walls](onion_shells_3/index.md) | Do the two gaps each hold a single region? | The core and the two gaps hold one, four and three voids. |
| [Five-arm cut](pathological_star_void/index.md) | Does the intended center reveal the cavity? | Four interiors survive with the origin blocked. |
| [Thin partition](two_chambers_septum/index.md) | Can the center go around a 1 Å partition? | The entire dividing section is covered and two enclosed chambers survive. |
| [Porous block](swiss_cheese_sparse/index.md) | Where do 27 nominal cut centers lead? | One channel connects 22 centers. The separate pocket contains none. |
| [Dense packing](packed_blob_dense/index.md) | Is one wet node meaningful? | Its enclosed space disappears between 1.4 and 1.402 Å. |
| [Loose packing](pathological_packed_blob_loose/index.md) | Which regions survive at 2 Å? | One channel leaves both a pocket and a void. |
| [A centered tetrahedral spike](tetrahedron_spike/index.md) | Does a long axial tip give a dry relief? | One pocket at 1.4 Å, a dry cell at 4 Å and a planar retained base. |
| [An off-center tetrahedral spike](tetrahedron_spike_2/index.md) | What changes when the tip is displaced? | Hull volume and capacity change while the one-opening result persists at 1.4 Å. |
| [Two blocks with a fully dry gap](two_blocks_fused/index.md) | Can contact exist without probe access? | One dry bank spans two distinct participants. |
| [A wet passage around a dry bridge](two_blocks_interface/index.md) | Can wet passage coexist with a dry bridge? | One channel with 15 openings surrounds a certified dry path. |
| [The same gap cut down to two slabs](two_blocks_interface_slabs/index.md) | What changes when the blocks are cropped? | The same wall contribution and opening count coexist with two dry banks. |
| [A wide gap with a free midplane](two_blocks_interface_wide_gap/index.md) | Does wider separation break the dry bridge? | The free midplane separates the banks and leaves one connected opening. |
| [Three blocks with two separate gaps](three_blocks_interface/index.md) | Which participants line each gap? | Two pockets each have wall atoms from the middle block and one neighbor. |
| [A buried cavity shared by two participants](interface_pocket/index.md) | Can two participants line an enclosed void? | Both contribute 24 wall atoms within one dry bank. |
| [An open cavity shared by two participants](interface_pocket_open/index.md) | What changes when the upper path is cut? | One pocket has a single mouth and wall atoms from both blocks. |
| [Shell with unequal openings](two_openings_pinhole/index.md) | Can a small opening pass the probe off its nominal axis? | One off-axis mouth and one broad mouth share a channel at 1.0 Å. The smaller mouth closes by 1.4 Å. |
| [Cavity with a solid island](void_with_island/index.md) | Can the probe move between opposite sides of an internal obstacle? | A 20-segment detour joins the two sides at 1.4 Å. At 2.2 Å a cavity survives with all three chosen points covered. |
| [Two surface depressions and an interior bypass](surface_depressions_with_interior_bypass/index.md) | Can the graph distinguish a route on the wall from an interior shortcut? | Three five-crossing paths share a depth join. Two follow separate low apertures, and the shorter route bypasses both. |
| [A trench with a slot](slotted_trench/index.md) | Does closing the direct way out leave a trapped interior? | The middle route touches the rim while six other exits remain. A larger probe seals the same interior. Compare local shape with access on four matched inputs. |
| [Trench with a terminal recess](trench_and_recess/index.md), [lateral entrance](trench_and_recess/lateral.md), [enlarged interior](trench_and_recess/larger_terminal.md) and [paired recesses](trench_and_recess/paired.md) | What changes when we move, enlarge or duplicate the recess? | The lateral approach requires a turn. Enlarging the terminal recess more than triples the enclosed volume at closure. Two equivalent recesses share one exposed course and separate into two voids at the same probe radius. |
| [Surface groove](surface_groove/index.md) | Can the probe travel along a shallow trench and reach its upper opening? | Every fitting center within a 16 × 4 Å footprint between the middle and upper layers can escape vertically throughout the 1.4–2.2 Å probe interval. [Compare the tube and both lattices](local_exits_and_walls.md). |
| [Surface funnel](surface_funnel/index.md) | Does the available span decrease steadily with depth? | An extra section reveals a widening missed by three equally spaced measurements. |
| [Deep indentation](surface_cleft/index.md) | Does depth distinguish a cleft? | The deep cone has equal spans in the two tested directions. The open trench has over six times as much room along its length as across it at half depth. |
| [Well inside a bowl](pathological_pocket_in_pocket/index.md) | Where does a subpocket begin? | Only the smaller probe reaches the lower well. Two separating cuts preserve mouth incidence and assign different volumes. |
| [Partly covered groove](partly_covered_groove/index.md) | Does a roof that blocks upward access trap the probe underneath? | From the checked station the probe must travel along the trench to exit. The verified detour is available whenever a probe fits at that station. |
| [Curved groove](curved_groove/index.md) | Do local widths follow a bend whose straight endpoint chord is blocked? | Three changing normals measure opposing walls along the course. Its entire checked band has an upward exit. |
| [Bent trench with unequal arms](bent_trench_width/index.md) | Can one opening lead to a cleft and a groove at the same floor depth? | All three direction windows recover both shapes on a single registered parent and retain unresolved intervals around the bend. |
| [Tapered oblique trench](tapered_oblique_trench/index.md) | Does a fixed-course volume estimate survive subdivision around an oblique bend? | The two arm observations, the turn and the uncertain remainder are read on one captured pocket. |
| [Wet morphology controls](wet_morphology_controls/index.md) | Can one open depression contain spans with different shapes? | The stepped floor has shallow and deep strips in the same pocket. Independent bounds separate their depth and width, and a transitional cut remains unresolved. |
| [Deep bent depression](deep_bent_depression/index.md) | Can a deeper cut retain the same mouth and local width? | The upper opening and three transverse spans match the shallow groove. The sampled vertical depths increase by 11.25 Å. |
| [Shallow surface bowl](surface_bowl_shallow_d2/index.md) | Can a mouth survive when the axis and adjacent sampled lines are blocked? | An off-axis witness confirms the remaining mouth at 2.2 Å. |
| [Deep surface bowl](surface_bowl_deep_d6/index.md) | How do depth and sideways room change with the probe radius? | A central path reaches 4.004 Å at 1.4 Å and 3.189 Å at 2.2 Å. The x and y spans remain similar. |
| [Thin tube with a 2.0 Å nominal radius](pathological_thin_tube_r20/index.md) | What access remains when atoms already obstruct the axis? | At 0.05 Å three regions reach 21 openings. The upper terminal faces are covered. |
| [Very narrow tube](pathological_thin_tube_r25/index.md) | Can the probe still traverse the tube when its axis is blocked? | An end-to-end route survives at 0.5 Å. At 0.7 Å the five remaining regions are enclosed. |
| [Thin tube with a 3.0 Å nominal radius](pathological_thin_tube_r30/index.md) | When does axial passage give way to enclosed regions? | A two-ended channel at 0.4 and 0.7 Å gives way to three voids at 1.4 Å. |
| [Thin tube with a 3.5 Å nominal radius](thin_tube_r35/index.md) | Does widening the tube preserve the through-path at 1.4 Å? | A two-ended channel at 1.4 Å gives way to four voids at 1.7 Å. |
| [Gap between two solid balls](pathological_two_balls/index.md) | How does the free space between two bodies meet their joint hull? | Four side contacts belong to one connected opening across 17 hull planes. |
| [Shallow blind well](blind_well_d6_r6/index.md) | How does a shallow pocket lose connected access as the probe grows? | One `Pocket` at 1.4 Å gives way to two at 2.2 Å. |
| [Blind well, 8 Å](blind_well_d8_r6/index.md) | Does the well stay open? | Archived hull reference and depth from the mouth. |
| [Blind well, 12 Å](blind_well_d12_r6/index.md) | Does the deeper cut split the free space? | Independent region count and public pocket. |
| [Well with a narrowed mouth](matched_well_collar/index.md) | Can a probe lose fit at one point while an enclosed region remains nearby? | Matched atomic centers, exact closure and fit limits, independent topology and public feature readback. |
| [Shell with uneven wall sampling](pathological_patchy_sphere/index.md) | How do openings in a sparse hemisphere change with probe radius? | Four openings close and one splits. The shell interior stays connected. |
| [Concentric shells](nested_spheres/index.md) | How does a growing probe affect the core and the gap between shells? | The core stays enclosed as the former intershell region divides into 69 separate voids. |
| [Solid ball control](solid_ball_control/index.md) | At what tested radius does the sampled solid exclude the probe throughout its hull? | A total of 27 free regions at 1.0 Å gives way to full exclusion at 1.4 Å. |
| [Rough surface and lattice interstices](rough_surface/index.md) | Which regions lie between the flat layers of a rough slab? | Sixteen sampled backing-layer interstices lie in separate enclosed regions at 1.4 Å. |
| [Two hollow spheres across a gap](two_voids_gap14/index.md) | Can the two closed interiors and the intervening open space stay separate? | Two `Void` features and one `Pocket` survive at both radii. |
| [Three-block junction](three_body_junction/index.md) | Which source blocks line the accessible central region? | All three contribute checked contacts, while the central opening count goes from ten to one. |
| [Helical tube](helical_tube/index.md) | How does a probe connect the ends of the sampled helix? | A 35.02 Å route at 1.4 Å and an 87.93 Å detour at 2.2 Å are independently certified. |
| [Passage through a simple cubic lattice](simple_cubic_lattice/index.md) | Can a probe cross the block and still be confined locally? | Three probes cross along every axis. At 1.875 Å a 3.75 Å central band prevents lateral escape. |
| [Three cubic faces on a regular lattice](pathological_perfect_cube/index.md) | How does the zero-wall rule classify a connected region with many hull openings? | At 0.4 Å there are 49 independently matched openings and one public `Percolating` with no `Mouth` children. |
| [Three cubic faces with displaced atoms](pathological_jittered_cube/index.md) | Which openings and public features survive the displacement? | At 0.4 Å the 49 openings correspond across both lattices. The displaced geometry is catalogued as one `Channel` with 49 `Mouth` children. |
| [Dumbbell: two chambers and a neck](dumbbell/index.md) | When does one enclosed region split into two, and what hierarchy reaches Topography? | Separate system/native readers; independent covered wall, connecting path, neck separator and finite-hull exclusion. Anchored native/public transition and provisional hierarchy agree; global physical hull availability and five-domain diagnosis remain open. |
| [One chamber with unequal necks](chamber_with_unequal_necks/index.md) | Which entrance first gives a probe access to the chamber? | Both mouths stay open at four probes. Two analytic neck thresholds and independent volume bounds explain when each entrance reaches both chamber halves. |

| Part | What the reader can inspect |
| --- | --- |
| System and question | Geometry, parameters, units, downloadable inputs and the phenomenon being isolated. |
| Independent reference | What is known, how it is justified and which conclusions remain unresolved. |
| DFND observations | Local clearances, regions, access, boundaries, metrics and their interpretation. |
| Original-method comparisons | Versions, settings, submitted inputs, original results and execution status. |
| Comparison and conclusions | Comparable observables, explained differences, limitations and development outcomes. |

Comparison helps identify concrete improvements. Distinguish a geometric error
from an input rejection, a different modeled object or a reporting convention.
Optional methods have different domains; failed or unsupported runs do not mean
zero pockets. The development collection and a later frozen evaluation panel
have different purposes, and synthetic results alone do not establish biological
accuracy.

## Run a case

Use a supported TopoMT installation and the development environment in
`devtools/conda-envs/development_env.yaml`. Notebook tools include JupyterLab,
IPyKernel, NBFormat, NBClient and Matplotlib. These are development/documentation
dependencies, rather than new TopoMT runtime requirements.

Open a notebook from its case directory and execute all cells in order. To execute
the first case from the repository root:

```bash
python -m jupyter nbconvert --to notebook --execute \
    docs/content/benchlab/synthetic/regular_tetrahedron/system.ipynb \
    --output system.executed \
    --output-dir /tmp/topomt-notebook-rerun
```

The tetrahedron's `system.ipynb`, `dfnd.ipynb` and `comparisons.ipynb` run
independently and do not execute original providers. The comparison stage
verifies retained original bundles and reconstructs accepted results without
external engines or requests; see its artifact guide to repeat original execution.
The closed shell's and opening variant's `system.ipynb` and `dfnd.ipynb` also run
independently without providers or server requests.

The local provider comparisons are recorded. CASTp 3.0 failed during upload;
CASTpFold accepted both aligned HETATM inputs, with results still pending at the
recorded poll. Those attempts do not yet provide CASTp pocket measurements.

TopoMT requires DepDigest >=0.12.0. An older editable sibling checkout can take
precedence over an installed package; verify the version imported by the notebook
kernel. A missing executable is recorded as unavailable. Provider execution
failure remains a failure, even when the native reference checks pass.

These notebooks also use PyUnitWizard's provisional `QuantityRecord` codec
(`qrec/0.3`). Until a published release includes it, use the tested source
revision `23554a7aca31cba144ef248b9771d4668815dd1c` recorded in
`devtools/requirements/controlled_suite_dependencies.txt`. The older controlled
revision lacked that API and failed test collection; the source pin is updated
with these notebook tests.

Each notebook reads versioned input artifacts and displays a new observation
report without overwriting the recorded reference files. Sphinx renders reviewed,
executed outputs; it does not launch optional providers during a documentation
build. Execution and scientific review are separate checks.

## Study sequence

The [strict concavity checks](strict_concavities.md) follow the earlier native
regions and openings into public features. The [near-planar sheet](sliver_sheet/index.md)
adds exclusion and multi-opening partition controls on a thin hull.
The [pocket mouth pair](pocket_intruder/index.md) adds a one-atom closure and
checks the ownership of an opening spanning adjacent hull faces.

The [joint six-case review](six_case_review.md) (2026-11-12)
receives 19 source-bound public profiles after the dumbbell delivery. Its
residence-point diagnosis explains nonlocal blocking in the tube exclusion
controls. It records the remaining public/all-atom qualification #181,
boundary budget #180, numerical ordering #184 and five-domain diagnosis #188.
The [public receiving audit](public_topography.md) follows their native results
into `Topography`. The [stronger 0.2 Å wall cover](closed_shell/closure_at_0p2.md)
resolves one earlier reference question. The [finite three-case acceptance](three_case_disposition.md) records delivered
physical patches/paths and conditional-volume references, the remaining
unavailable quantities and the conditions for a next synthetic study. The tube
and dumbbell units are established; their open scientific questions remain visible.

1. **Regular tetrahedron:** residence versus face transit and probe-dependent
   connectivity; independent circumradius formulas.
2. **Sampled closed shell:** atomic-ball wall sealing and volume definitions.
3. **Shell with an opening:** exterior connectivity and mouth interpretation.
4. **Tube:** passage, bottlenecks and the limits of a graph skeleton.
5. **Two chambers with a neck:** residence regions, communication and separation.

Study units separate the system reference and native analysis into independently
executable notebooks. The closed shell includes a
separately declared small-probe escape witness on its unchanged atomic input.
The opening variant derives from that same wall and retains parent atom IDs.
Later cases enter the collection
after their input assumptions and independent expectations have been reviewed.

## Run the public reader notebooks

Open the case's `public_topography_v2.ipynb` from its directory in a fresh
kernel using the TopoMT checkout and [development environment](#run-a-case).
The readers inspect public features and their supports, replay independent
certificates, and recompute the declared volume measurements. The opening
study reads the parent system from the closed-shell case in the same checkout.
