# Topography conceptual-contract implementation route

Original decision: 2026-09-30. Status: **static delivery in progress**.
Normative decision: [topography_conceptual_contract.md](topography_conceptual_contract.md),
recorded by [#59](https://github.com/uibcdf/topomt/issues/59).
This broad route lives outside the report queues; its bounded work has owning
issues. Closing the conceptual decision does not complete these runtime gates.

## Complete the static DFND-to-Topography flow

The [geometric closeout](DFND/stage_6_closeout.md) qualifies the
declared static panel. The [wet delivery plan](DFND/wet_feature_delivery.md)
owns the existing acceptance criteria for individual measurements. This
sequence takes those results through family interpretation, registration
and public readback, and extends the coverage to solid-side and mixed
features. Track the evidence by family and capability in the
[coverage matrix](DFND/wet_feature_delivery.md#coverage-matrix).

| Order | Delivery | Acceptance from the user's point of view | Owning work |
| --- | --- | --- | --- |
| 1 | Nested wet features and local motifs | Recover a chamber or subpocket by its own feature ID when an independent check supports a unique connected extent, its openings or portals and its `part_of` relation. Retrieve junctions, throats and competing extents from the parent. Check both a held-out unique case and an ambiguous case with the same mouth incidence but different volumes. Start with the [ranked-window replay](../docs/content/benchlab/synthetic/chamber_with_four_windows/ranked_window.md). | [#179](https://git.uibcdf.org/MolI/topomt/issues/179) · [#38](https://git.uibcdf.org/MolI/topomt/issues/38) |
| 2 | Wet family interpretation | Recover an enclosed volume through closure and fit loss. Distinguish a supported pocket from an open depression where trapping evidence permits it. Read where a route is confined, exposed or unresolved at a stated probe and length scale. Preserve physical apertures across relabeling and filtering. Qualify any refinement on independent cases before changing a catalogue rule. | [#178](https://git.uibcdf.org/MolI/topomt/issues/178) · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) |
| 3 | Spatial support, boundary atoms and relations | Follow a feature ID to its original frame, spatial extent and source atom IDs, including after a reordered selection and a saved readback. Apply the support, wall and contactable atom roles to delimited subregions. Decide and test any public lining convention. Verify parent and child lifecycle, uncertainty, units and unavailable results. | [#37](https://git.uibcdf.org/MolI/topomt/issues/37) · [#38](https://git.uibcdf.org/MolI/topomt/issues/38) |
| 4 | Dry relief and mixed interfaces | Qualify positive-area dry adjacency and the localization of outward surface relief on a reserved protrusion and a buried dry control. Verify local extent before registering a convexity. For a mixed interface, recover the supported patch and identified participants, using a control where geometric banks and molecular participants differ. The habitat of the probe center, structural contact and probe-body reach keep their own supports throughout. | [Dry validation](DFND/validation_plan.md) · [Native catalogue](DFND/feature_catalog.md) · [#38](https://git.uibcdf.org/MolI/topomt/issues/38) |
| 5 | Chemical and molecular use | Read the wall polarity with the contributing atoms, weights and method declared. Check a separate pose's contacts and occupancy against independent references. After the synthetic phase, test whether verified accessibility adds information about observed fragment occupation beyond volume and a detector score. | [#151](https://git.uibcdf.org/MolI/topomt/issues/151) · [#39](https://git.uibcdf.org/MolI/topomt/issues/39) · [#191](https://git.uibcdf.org/MolI/topomt/issues/191) |

### Ten milestones for the static handoff

**1 January 2027.** These steps organize the five deliveries above.
Use the first eight to decide when to leave the synthetic phase. Record
what passed, what remains ambiguous and the scope of any deferred option.
Keep the molecular questions in steps 9 and 10 for the subsequent phase.

| Step | Current evidence and next acceptance decision |
| --- | --- |
| 1. Reconcile BenchLab inputs | **Inventory complete.** The [source review](DFND/static_projection_gates.md#benchlab-and-catalogue-inventory) accounts for all 73 files and 72 distinct profiles. |
| 2. Measure complex openings | [Both local paths](DFND/fold_section_protocol.md#continuous-transverse-widths) narrow continuously over twice the inset. Keep competing origins explicit and establish the wider extent across patches. |
| 3. Distinguish whole and local shapes | [Four open depressions](DFND/depression_controls_2026_12_31.md) retain the same one-opening family. The trench differs from both radial cuts. Require independent whole-extent evidence before assigning a dominant `Groove`, `Cleft`, `Pocket` or `OpenConcavity`. |
| 4. Delimit nested wet features | The [bowl and well](../docs/content/benchlab/synthetic/pathological_pocket_in_pocket/index.md) have two cuts with the same incidence and different volumes. Require a unique nonaxial extent, bypass control and stable parent relation before registering a child. |
| 5. Attribute the wall and chemistry | [Four parent atom lists](DFND/depression_controls_2026_12_31.md#atoms-and-dry-connectivity) survive readback. The [five shells](DFND/shell_controls_2026_12_31.md#atoms-and-dry-support) verify exact physical wall ownership beyond tetrahedral support. Require separate support for any admitted child. Show how wall areas, contacts, missing chemistry and source identifiers affect any lining or polarity report. |
| 6. Generalize dry and mixed features | The [final catalogue panel](DFND/catalogue_relief_interfaces_2027_01_01.md) qualifies the rank-two spike controls, bank connectivity, participant declarations and wall attribution. Dry relief with a full-rank reference and projected mixed-interface registration retain their [dedicated controls](DFND/relief_and_interface_admission.md). Extend localized realizations on molecular coordinates under #37 and #38. |
| 7. Review execution cost | [Independent measurements](DFND/truxy_factor_review_2026_12_31.md#fresh-process-replay) qualify #19 and #16 separately over #13 for isolated replay. Keep balanced repetition and reuse across radii under [#198](https://git.uibcdf.org/MolI/topomt/issues/198) and [#201](https://git.uibcdf.org/MolI/topomt/issues/201). Check the [contact proposal](https://git.uibcdf.org/MolI/topomt/issues/38#issuecomment-23871) independently. Preserve SciPy/Qhull as the reference. |
| 8. Certify the static flow | The [installed depressions](DFND/depression_controls_2026_12_31.md#installed-replay), [shells](DFND/shell_controls_2026_12_31.md#installed-replay), [layers and packings](DFND/layer_controls_2026_12_31.md#installed-replay) and [spikes and interfaces](DFND/catalogue_relief_interfaces_2027_01_01.md#installed-replay) exercise unique ownership, physical openings and registration through readback. Catalogue coverage is complete. Use the [matrix](DFND/wet_feature_delivery.md#coverage-matrix) to choose observables qualified for a controlled molecular transfer. |
| 9. Compare molecular cases | The [first matched panel](DFND/static_molecular_panel_2027_01_01.md) covers three inputs, common carriers, explicit aperture definitions and clearance of verified paths. Extend independent comparisons by observable under [#188](pending_proposals/dfnd_comparable_observables.md). |
| 10. Test fragment occupation | The [2PK4 ligand-position control](../docs/content/benchlab/molecular/2pk4/index.md#probe-fit-at-the-deposited-ligand) qualifies fixed points on a deposited receptor. On held-out structures, measure the incremental information from accessibility over volume and detector scores under [#191](https://git.uibcdf.org/MolI/topomt/issues/191). |

### Delivery evidence and transition to proteins

**27 December 2026.** Finish the static DFND-to-Topography flow and the
synthetic BenchLab cases before starting new protein studies and comparisons
with original third-party results. Keep the experimental question in delivery
5 for the molecular phase. Requiring a held-out protein result before
leaving the synthetic phase would make this sequence circular.

The [review of 14 original result families](provider_observations.md)
supplies examples for deliveries 3–5. Use the chamber wall fractions,
route profiles and two-sided interface to specify what a reader needs to
recover. Replaying these records does not qualify a matched comparison.

The [unequal-arm bend](DFND/wet_morphology_hierarchy.md#a-held-out-elbow-with-two-shapes)
advances deliveries 2 and 3 at 1.25 Å. The local reader reports a
cleft-like run and a groove-like run on the same source-bound
parent, with both exits reaching its original mouth. Retain the
unresolved support when deciding whether a local shape describes
the entire finding.

The [coverage follow-up](DFND/wet_morphology_hierarchy.md#the-spatial-reach-of-the-two-runs)
checks the same parent through its public joint partition. Endpoint
projection leaves 22.38% of the volume outside both bands and lets
the groove band reach a sector in the narrow arm. Require evidence
of continuation through measured cross sections before describing
those band volumes as support for a whole feature.

The [section-chain comparison](DFND/wet_morphology_hierarchy.md#where-a-traced-chain-falls-short)
checks that continuation with witnessed crossings. It keeps the
far end of the narrow arm out of the groove. Adding two
transverse planes also removes part of a verified clear cleft
strip from the chain. The next support test must recover that
strip by its transverse connection to the observed course.

The [transverse-section comparison](DFND/wet_morphology_hierarchy.md#transverse-support-on-the-unequal-arm-bend)
recovers the clear strip and excludes the far end in both layouts.
The support volumes are stable for the two tested station sets.
The [lateral transfer](DFND/wet_morphology_hierarchy.md#transfer-to-the-lateral-recess)
checks the rule on an independent branch and follows the capture
through exact closure and public readback. The two station sets
recover the trench support when the separator is supplied. They
overreach into the recess when the arrangement lacks that cut.
Evaluate how to propose and verify a separator before using
whole-feature assignment at a branch.
The [inferred separator](DFND/wet_morphology_hierarchy.md#inferred-separator-and-identity-across-radii)
passes the two open recess controls and the bypass control. At
contact a different cut wins within the residual pocket. Require
distal identity across radii before using the cut for a stable
parent or subordinate feature relation.
The [recess lineage study](DFND/wet_morphology_hierarchy.md#retaining-the-same-recess-at-contact)
establishes that identity on the inferred lateral cut and the two
supplied paired cuts. The next decision is how that verified interior
and the measured approach coexist with standalone groove and cleft
features in `Topography`.

The [static gate review](DFND/static_projection_gates.md) adds a
source inventory, public dry and mixed controls and an exact
distinction between a shallow trench without clearance maxima and
a deep strip that traps a larger probe. The source reconciliation is
complete. The whole-feature criterion remains open before handoff.

The [terminal continuation comparison](../docs/content/benchlab/synthetic/slotted_trench/trench_ends.md)
extends the supplied strips and accounts for the remaining end bands.
The two bands past the last roof exits lose all fit as their cuts
close. The lateral and paired recesses retain distal volumes at neck
closure. Use this comparison to test automatic extent selection while
retaining unresolved shape and equivalent interiors.

The [inferred cuts](../docs/content/benchlab/synthetic/slotted_trench/trench_end_inference.md)
recover the contrast on the regular controls without a supplied
course or section. The terminal cuts qualify fits and detours. The
larger-radius descendants identify candidate atomic layers for one
lateral and two equivalent recesses. Transfer this selection beyond
regular, plane-aligned walls before admitting the corresponding
whole features or subordinate features on unknown structures.

The [bent and oblique transfer](../docs/content/benchlab/synthetic/trench_and_recess/irregular_transfer.md)
checks local end cuts on an open bend and an inferred oblique neck
in a modified recess. Both sides of each bend cut keep their escape.
Each recess has one independently certified enclosed descendant.
In the tilted-hull control the inherited hull directions propose
zero cuts, and the planes of Delaunay faces recover the withheld
neck. The [bend volume accounting](../docs/content/benchlab/synthetic/bent_trench_width/extent.md)
locates the unassigned elbow and ends, and detects a spurious groove
claim after longitudinal subdivision. The
[fixed-course transfer](../docs/content/benchlab/synthetic/tapered_oblique_trench/index.md)
reproduces attributed volumes across cuts on the right-angle and
tapered oblique cases and reads the observations from their captured
parent. The [automatic follow-up](../docs/content/benchlab/synthetic/tapered_oblique_trench/inferred_windows.md)
recovers windows with independent volume checks on both bends and
abstains on a comparable-width transition. Its course uses a
rectangular hull face carrying the original opening. Check the frame
on oblique and folded supports before selecting an automatic policy
for protein pockets. Assess noncoplanar and multiple-patch cuts before
changing promotion.

The [mouth and extent transfer](DFND/mouth_extent_and_molecular_pilot_checkpoint.md)
adds the nonrectangular roof, fold and competing-mouth controls.
The public reader recovers the measured local volumes on the
captured parent and exposes competition and unassigned support.
The molecular pilot registers 2PK4 aperture charts, a spatially
matched void in 1CRN and the two internal mouth witnesses of 2LYZ.
The [fold sections](DFND/fold_section_protocol.md) extend this evidence
to two interior strips. General folded shape admission and the 23
remaining catalogue studies retain their own acceptance checks.

| Delivery | Evidence from source and synthetic controls | What remains before the molecular phase |
| --- | --- | --- |
| 1 | [Two to four registered rooms on a Channel](DFND/registered_axial_chambers.md#registering-the-complete-chain), [section minima between samples](../docs/content/benchlab/synthetic/chamber_with_four_windows/window_localization.md) on six arms, [four competing extents](../docs/content/benchlab/synthetic/chamber_with_four_windows/staggered_window.md) and [directional changes at two scales](../docs/content/benchlab/synthetic/chamber_with_four_windows/arm_area.md) on both staggered arms | Keep competing nonaxial boundaries visible and require independent evidence before selecting a child. |
| 2 | Fixed-probe families, exposure, local confinement and [shape versus escape](../docs/content/benchlab/synthetic/wet_morphology_controls/shape_and_escape.md) at seven radii, [the fold and roof](../docs/content/benchlab/synthetic/wet_morphology_controls/fold_and_roof_escape.md), [strip coverage](../docs/content/benchlab/synthetic/wet_morphology_controls/strip_coverage.md), [well descendants](../docs/content/benchlab/synthetic/matched_well_collar/anchor_ownership.md), [shelf access](../docs/content/benchlab/synthetic/surface_shelf_to_core/entrance.md), [selective closures](../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions.md), [terminal recess](../docs/content/benchlab/synthetic/trench_and_recess/index.md), [lateral approach](../docs/content/benchlab/synthetic/trench_and_recess/lateral.md) and [larger interior](../docs/content/benchlab/synthetic/trench_and_recess/larger_terminal.md) | All [four reserved controls](DFND/trench_and_recess_controls.md) are complete, including the [paired entrances](../docs/content/benchlab/synthetic/trench_and_recess/paired.md). The [independent slotted trench panel](DFND/wet_morphology_hierarchy.md#transfer-to-a-slotted-trench) separates access from shape. Review transverse steps and six openings on the same face before classification changes. |
| 3 | [Chamber atom roles](DFND/registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat) reach terminal and [interior IDs on two meshes](../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain.md#which-atoms-line-the-two-interior-chambers). The [molecular selection check](topography_input_context.md#molecular-atom-order) preserves the source map for both hydrogen policies on a tied mesh. | Apply the same role checks to the next admitted support. Keep alternatives scoped separately and document the lining convention for each method. |
| 4 | Dry caps, competing reliefs, declared participants, bounded interface patches and local shore disks | Resolve or retain competing directional supports and test mixed relations against distinct participant and dry-bank controls. |
| 5 | [Hydrophobic matches and wall patches](DFND/feature_wall_areas.md#reference-state-chemistry), [mapped group scales](DFND/feature_wall_areas.md#ordered-group-annotations) and [resident occupancy](DFND/resident_pose_evaluation.md#what-the-tube-measures). The [public traversal profile](DFND/route_chemistry.md#reading-a-traversal) preserves missing labels and [distinct sites within one residue](DFND/route_chemistry.md#a-mixed-residue-on-an-authored-channel). BenchLab checks [limiting atoms along two arms](DFND/route_chemistry.md), [disjoint route and wall atoms](DFND/route_chemistry.md#disjoint-limiting-atoms-and-local-wall-atoms) and [different sites within each group](DFND/route_chemistry.md#different-atoms-of-the-same-group). The pose controls separate [fixed spatial fill](DFND/fixed_space_pose_study.md) from [reach by two or three pockets](DFND/pose_reach_study.md#asymmetric-gates-and-the-triangular-prism), including [three partial owners](DFND/pose_reach_prism.md#measurements) and [mixed reach on overlapping and bent poses](DFND/pose_reach_mixed.md#results). [Paired site access](pending_proposals/paired_site_access.md) distinguishes direct obstruction from a closed receptor gate. The [public reach query](DFND/pose_reach_mixed.md#public-reach-query) separates multi-parent probe reach on a pose from G3 resident occupancy. | Review group scales separately. Keep limiting length distinct from wall area. Resolve or decline competing extents before ranking subpockets. |

Before handoff, reconcile each synthetic case with the
[coverage matrix](DFND/wet_feature_delivery.md#coverage-matrix). The
[current inventory](DFND/static_projection_gates.md#benchlab-and-catalogue-inventory)
counts packaged inputs, navigable pages and indexed table entries separately.
The [profile manifest](evidence/synthetic_source_profiles_v1.json) binds
coordinates and radii and identifies the historical tube alias. Keep
generated controls and study-specific variants explicit.
Track each applicable profile through independent checks, DFND, public
readback and installed replay. Preserve unresolved cases and their owners.
Use [#188](pending_proposals/dfnd_comparable_observables.md)
for definitions and [#189](archive/dfnd_separated_gates_comparators.md)
for the matched synthetic comparison. A detector's lack of a route
output gives no evidence about whether a route exists.

Extend the [molecular collection](../docs/content/benchlab/molecular/index.md)
from the archived 1CRN spatial registration and the
[2LYZ comparison](../docs/content/benchlab/molecular/2lyz/index.md)
under [#190](archive/dfnd_2lyz_mouth_comparison.md). Each protein
gets a study unit with frozen coordinates, preparation and source index map,
radii, probe, exterior convention and settings. Follow the raw DFND graph
through the public finding, support, apertures, atom roles and readback.
Preserve the original provider's version, output and definitions alongside
the mapped result. Compare location, accessibility and geometric extent
only where the observables match. Report inconclusive cases and costs.
Then test the added value of accessibility for occupied subpockets under
[#191](pending_proposals/dfnd_fragment_subpocket_accessibility.md).

For later work on cryptic pockets, distinguish [blind recovery
#203](https://git.uibcdf.org/MolI/topomt/issues/203) from ranking within
a known site. First withhold the location and opening schedule of a
synthetic chamber. Test [partner occlusion #204](https://git.uibcdf.org/MolI/topomt/issues/204)
by comparing the assembly and the receptor at identical coordinates.
During molecular case selection, [review CryptoBank #205](https://git.uibcdf.org/MolI/topomt/issues/205)
for traceable apo/holo candidates, data terms and ambiguous controls.
Keep site labels and holo ligands out of sampling, detection and ranking
until predictions are frozen. The [trajectory itinerary](DFND/dynamic_topology.md)
retains separate tracking and sampling questions.

### Results by delivery

For deliveries 3 and 4, the [local wet-wall controls](../docs/content/benchlab/synthetic/local_exits_and_walls.md#register-a-local-wet-wall-contact)
qualify a saved relation from one incident region to a certified disk and dry
bank. The register distinguishes two owners of the same polygon and excludes
tangency and remote-only reach. The [chamber study](../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md)
independently checks the atomic surface on each registered subregion.
Identifying which atomic contacts are reachable through a specific shore
disk remains a separate question.

The [paired-aperture study](../docs/content/benchlab/synthetic/chamber_with_four_windows/paired_apertures.md)
adds an ambiguity control and a failed positive control for delivery 1.
The ranking abstains even when the areas of the two designated
windows separate. Keep the competing physical extents available from
the parent and review the selector before any wider admission.

The [multiscale transfer](../docs/content/benchlab/synthetic/chamber_with_four_windows/window_scales.md)
tests persistence of the volume contrast on two further geometries.
It excludes symmetric necks but retains an equal-area interior cut
in the single-window fixture.

The [contraction test](../docs/content/benchlab/synthetic/chamber_with_four_windows/window_transition.md)
resolves that earlier tie on the sampled leg. In a new matched pair
four atoms outside the construction box determine whether the next
section narrows or reopens. The two controls preserve identical checked
volumes and mouth assignments. Both retain the same 32.04% disputed
fraction on the parent. A half-step sampling offset hides the strict
minimum between two equal sections in the original sampled profile.

The [interval search](../docs/content/benchlab/synthetic/chamber_with_four_windows/window_localization.md)
recovers the same 52 section minima and area bounds on three grids.
The archived volume contrasts give the same two selections and four
abstentions. The geometric proof uses coplanar atom centers and an
exposed disk arc where available. The analytic two-plane control
returns an interval containing the true minimum. Delivery 1 still
requires a separate justification for selecting a connected chamber
extent among competing valid cuts.

The [staggered wall study](../docs/content/benchlab/synthetic/chamber_with_four_windows/staggered_window.md)
separates three questions. The minimum area for probe centers lies
between the two positions of tightest fit along the axis. Three
successive area bounds resolve the direction of narrowing even when
the position remains an interval. Both geometries admit the same four
alternative boundaries on the parent Channel. Use these cases to
guard against turning a local descriptor into an ownership decision.

The [connected areas](../docs/content/benchlab/synthetic/chamber_with_four_windows/arm_area.md)
confirm a minimum at the same station in both arms at two short
steps. Only the comparison with adjacent windows separates the
two trends. Record the step and travel direction with that
observation. The same Channel retains every volume alternative.

For delivery 2, the [three strip controls](DFND/notebook_laboratory_checkpoint.md#28-december-2026-whole-and-local-shapes)
show why the length of a course, the shape along it and the fractions
of opening and volume that it covers must stay separate. The
[access comparison](DFND/notebook_laboratory_checkpoint.md#28-december-2026-access-and-interior)
under #178 shows that a region can outlive a chosen point and that
blocking a separating section can leave both sides open. The
[competing routes](DFND/notebook_laboratory_checkpoint.md#28-december-2026-competing-routes)
under #179 show why a local obstruction and a global height limit
can have different effects on escape. The [terminal recess](DFND/notebook_laboratory_checkpoint.md#28-december-2026-terminal-recess)
loses all escape through an internal cut. The same four atoms line
both sides even after closure. The [lateral attachment](DFND/notebook_laboratory_checkpoint.md#29-december-2026-lateral-recess)
preserves opening footprint, closure and side volumes. At the two open
radii a turn becomes necessary from either end of the same course.
Check both centers in the [size control](DFND/notebook_laboratory_checkpoint.md#29-december-2026-larger-terminal-recess).
The old station keeps its local fit limit even as enclosed volume
more than triples at closure. In the [paired control](DFND/notebook_laboratory_checkpoint.md#29-december-2026-paired-entrances)
the two entrances have equal support under reflection and serve
different interiors. Their shared course counts once. The
[slotted trench transfer](DFND/wet_morphology_hierarchy.md#transfer-to-a-slotted-trench)
recovers separate exits and enclosure on new inputs. The shallow
route highlights a width measured along the trench at a short
transverse step. The six-window capture has a `Channel` with every
mouth on the same face. Review these two interpretations before
testing a revised selector or changing public families.

The [rectangular tubes](../docs/content/benchlab/synthetic/two_chamber_tube/rectangular_throats.md)
complete the held-out check for the single-throat axial pair. They
also distinguish a unique limiting passage from a unique two-room
decomposition. The [serial query](DFND/public_axial_capacity.md#ordered-rooms-at-the-captured-probe)
measures the whole chain on the Channel, even when two adjacent rooms
have no original openings and two passages close at the same radius.
Deliveries 1 and 3 now include [registering the chain](DFND/registered_axial_chambers.md#registering-the-complete-chain).
One `part_of` per room records all of its portal incidences. The
two-cut atom and [occupancy checks](DFND/resident_pose_evaluation.md#interior-chambers-in-a-series)
cover the interior rooms on two meshes. The nonaxial and subpocket
questions retain separate qualification.

For delivery 3, the
[snapshot guard](../tests/test_feature_chamber_evaluation.py) now
checks reloading the parent and replaying its competing extents with
the original identities and volume bounds under a different unit policy.

For delivery 2, the [matched-well study](../docs/content/benchlab/synthetic/matched_well_collar/index.md)
separates mouth closure from fit loss at a pair of anchors.
Both geometries start as one-mouth `Pocket` features. At the
same larger probe, one stays open and one becomes a `Void`.
At still larger radii both contain a checked enclosed interlayer
region while the lower center is excluded. Use the independently
checked volumes and opening areas in the interpretation before
assigning a trapping verdict to a whole feature.
The [well volume partition](../docs/content/benchlab/synthetic/matched_well_collar/volume_partition.md)
now follows the original Pocket and a separately selected void
across radii. Its public balance identifies open, enclosed and
lost-fit fractions on the same starting support. Whole-feature
classification can use that evidence together with the spatial
distribution of exits.

The [open-volume and mouth ancestry study](../docs/content/benchlab/synthetic/surface_groove/open_volume_ancestry.md)
adds the original groove and shallow well at three radii. It checks
loss of fit against a continuous absence-of-trapping proof and follows
the physical boundary patches through the split in the shallow well.
Use these cases as controls on any proposed catalogue refinement that
interprets fragmentation or loss of open volume as evidence of trapping.

The [bowl and groove comparison](../docs/content/benchlab/synthetic/open_depression_depth.md)
adds entry depth and lateral spans measured on a fixed physical frame.
Its shallow countercontrol has a registered aperture at 2.2 Å even
though all 13 fixed lines miss it. Any candidate morphology based on
directional accessibility must preserve this distinction.

The [matched covered groove](../docs/content/benchlab/synthetic/partly_covered_groove/index.md)
holds the original floor and side walls fixed. The added roof
requires a detour and shifts the opening area, while the limiting
fit and escape radii coincide at the selected station. The
compatibility query changes from `Groove` to `Cleft` at 1.2 Å
as the buriedness increases from 6 to 13 graph steps. Preserve
physical depth, lateral shape, coverage and trapping as separate
observations before revisiting the public refinement.

The [matched bent depressions](../docs/content/benchlab/synthetic/curved_groove/local_sections.md)
compare identical upper openings and equal widths along three
changing normals. The deeper cut raises the physical depth-to-width
ratio while preserving distributed upper exits. Its local-capacity
`Pocket` label is available alongside exact fit and escape evidence
for the sampled low positions. The [inferred frame](../docs/content/benchlab/synthetic/curved_groove/inferred_frame.md)
recovers the same contrast on the exposed aperture and distinguishes
a verified straight span from a bent or compact opening in the
tested controls. Its straight and deep profiles also overlap in
depth relative to width. The
[wet morphology controls](../docs/content/benchlab/synthetic/wet_morphology_controls/index.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) now certify
an interior ribbon in the deep bend and separate depth, width and
longitudinal support on five held-out geometries. Two local shapes
can coexist under one public `Pocket`. The
[automatic support follow-up](../docs/content/benchlab/synthetic/wet_morphology_controls/local_support_selection.md)
recovers tested planar and corner routes, distinguishes continuous
paired-wall runs from their total length, and certifies persistent
enclosed boxes over full radius intervals. Automatic depth and
width on the same support and local trapping while another part
stays open are qualified on the
[local shape and closure controls](../docs/content/benchlab/synthetic/wet_morphology_controls/local_shape_and_closure.md).
The [stability panel](../docs/content/benchlab/synthetic/wet_morphology_controls/shape_stability.md)
tests both probe radius and section depth. Certified
continuation can preserve the original support when a
fresh section route moves sideways. The
[fold and roof transfer](../docs/content/benchlab/synthetic/wet_morphology_controls/folded_and_covered_transfer.md)
measures where that continuation ends and follows the retained
covered station to its original mouth. Use those partial supports
with the mixed stepped case in the
[parent shape reader trial](../docs/content/benchlab/synthetic/wet_morphology_controls/parent_shape_observations.md).
It follows mixed and unresolved observations by captured
support under #178 and verifies saved readback and renaming.
The [escape comparison](../docs/content/benchlab/synthetic/wet_morphology_controls/shape_and_escape.md)
finds equal trapping intervals on two selected lines with different
local shape evidence. Even the same total number of exterior patches
can give different access from a position. Keep the component and its
own openings with each reading. The [two partial supports](../docs/content/benchlab/synthetic/wet_morphology_controls/fold_and_roof_escape.md)
show why a broken line or an obstructed view cannot establish trapping.
On the fold an interior detour joins both intervals. Under the roof
the chosen station has an escape whenever it fits, while two nearby
points become trapped. Preserve the unresolved width on the fold and
the one-station extent under the roof when testing the hierarchy.

Delivery 3 has [localized atom-role evidence](../docs/content/benchlab/synthetic/wet_morphology_controls/local_atom_roles.md)
for a box on the admitted stepped-floor span and one at the covered
station. Source-indexed physical contacts survive reversed selection
and saved readback. Carrier membership follows the actual mesh in
each capture. The [localized ownership study](../docs/content/benchlab/synthetic/separated_gates/local_atom_ownership.md)
extends this evidence to two wet parents with shared carriers. Narrower
boxes delimit the contribution of each wall atom, and independent
point and curve controls identify limiting contact without wall area.
The original parent, mouth and measurement box support a repeat query
after local save, rename and unit changes. Reuse on another parent or
occurrence is rejected. A public contract for measuring arbitrary
registered supports remains under [#37](https://git.uibcdf.org/MolI/topomt/issues/37).

The [dry cap and buried core](../docs/content/benchlab/synthetic/dry_cap_and_buried_core/index.md)
starts delivery 4 with an independently known relief plane. The same
dry bank contains an exposed cap and a buried tetrahedron. Whole-graph
face incidence, cap height, clipped volume and projected footprint
agree with the geometric reference. The separate local wet study
uses supplied participant labels on the exact atomic wall. In that
fixture two participants can contribute to one pocket in the absence
of dry banks. Overlapping selections retain both contributions.
The [folded reference follow-up](../docs/content/benchlab/synthetic/dry_cap_and_buried_core/folded_reference.md)
recovers two base planes in a supplied direction on one-site
relief controls. The clipped cap has positive volume on eight
dry carriers, and the measurements survive a mesh change caused
by reversing source order. The
[multisite control](../docs/content/benchlab/synthetic/dry_cap_and_buried_core/multisite_relief.md)
adds a connected cap with a coplanar interior site. The whole cap
has volume $5/6$ nm³ with or without that site. Keep the grouped
extent because the individual removal effects measure a different
quantity. The [competing dry extents](../docs/content/benchlab/synthetic/dry_cap_and_buried_core/competing_relief.md)
measure the overlap and remainder of two tip hypotheses on the
same cap. An individual assignment must cover the parent extent
and have disjoint interiors. Keep the common and unassigned support
when either condition fails. The two samplings show why the
absence of overlap alone does not qualify a split.

The [fused-bank study](../docs/content/benchlab/synthetic/fused_bank_participants/index.md)
now resolves two participant selections through the saved MolSysMT
input context. The same dry bank contains source atoms of both
participants. An exact box cut distinguishes their local and
whole-pocket wall evidence. A wrong support kind, a changed
probe and an independent source occurrence fail the trial wall
endpoint checks. The
[contact-only study](../docs/content/benchlab/synthetic/contact_only_interface/index.md)
uses one explicit pair criterion on three dry frames and on the
fused-bank pocket. Pairs and their midpoints persist at and below
the distance threshold on a fully dry hull. Atom-only evidence
survives a reprobe of the same frame. Pocket wall evidence uses
the captured wet result. The
[planar patch trial](../docs/content/benchlab/synthetic/planar_interface_patch/index.md)
recovers two exact facing areas from captured selections and
DFND dry slices. Pair distance and projected area produce distinct
outcomes, and the declaration survives a negative assessment.

The [admission delivery](DFND/relief_and_interface_admission.md)
adds a captured dry group record with unresolved alternatives and
an explicit public path to a bounded projected interface. Two
disjoint molecular selections on the retained frame supply the
declaration. Compute the area separately and register a feature
only with qualified positive-area dry support. Removal of the
feature preserves the declaration. Explicit whole-group
`Protrusion` registration now stores the certified hull difference
by feature ID together with its dry carriers and optional hypotheses.
The [oblique patch control](../docs/content/benchlab/synthetic/planar_interface_patch/oblique_support.md)
recovers a supplied direction using disjoint sections of six dry
tetrahedra. The same support is available from public registration
with a supplied normal and an exact squared gap comparison. The
[local dry control](../docs/content/benchlab/synthetic/dry_cap_and_buried_core/local_dry_relief.md)
qualifies a cap beside wet carriers and withholds registration when
a cap carrier is wet. The
[polygonal realization](../docs/content/benchlab/synthetic/local_polygonal_interface/index.md)
extends admission to two convex footprints with local dry carriers.
The typed `realizes` relation ties the registered feature to the
participant declaration and exact support. Broader participant
realizations, general mixed relations and direction-independent
relief discovery remain under
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).
The [directional candidate control](../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md)
proposes groups before registration and keeps the exact intersection
and uncovered extent of competing hypotheses. The
[footprint gap control](../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_gap.md)
qualifies an explicit union that retains gaps and counts shared
area once. The dry-relief sensitivity controls distinguish a change
of viewing direction, remeshing of the same boundary and displacement
of the boundary at the same volume.
Exact extent comparison now measures the common volume and both
differences across the captured meshes. The two-axis tilted cap
and lateral shift provide independent geometric checks. The
[projected topology controls](../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_topology.md)
separate closed connectivity, shared segment connectivity and
bounded holes without attaching these descriptors to the wet graph.
Same-capture directional comparison links multiple dry features by
positive volume intersection while retaining candidates without a
match. Projected boundaries now locate each bounded planar hole
and its islands.

For each delivered family, run the public entry point on the frozen
input and follow the finding by feature ID through measurement, optional
motifs, relations and saved readback. Compare the wet and dry results
against the independent reference at the claimed scope. Qualify the
packaged API and executable example with explicit numerical tolerances
and resource measurements. Keep optional volume, sweep and stochastic
analyses out of routine detection. Record open or inconclusive controls
in the [laboratory checkpoint](DFND/notebook_laboratory_checkpoint.md).
The [fixed-DFN probe studies](DFND/probe_thermodynamics_and_kinetics.md)
and [time-dependent tracking](DFND/dynamic_topology.md) have their own
acceptance criteria.

## Development history

Scheduling update (2026-10-01): the user has selected joint DFND/Topography
work, starting with [the audit and roadmap](DFND/audit_topography_2026_10_01.md).
The bounded [copy correction](archive/topography_shallow_copy_indexes.md) (#74)
is implemented and guarded. The next implementation slice is #60's
ownership/context/support contract, with numerical/reference validation #75/#76.
Its [native numeric snapshot slice](DFND/checkpoint_geometry_snapshots_2026_10_01.md)
is implemented and measured; source recovery and neutral public support/mutation
adoption remain open.
The subsequent [input-context slice](topography_input_context.md) delivers
selected-frame molecular recovery, shared numerical storage, explicit source
mapping and source-rebinding rejection. The original input reference remains
a compatibility reference. The [spatial support slice](topography_spatial_support.md)
binds typed references for strict DFND regions and Mouths and records explicit
unavailability for original Pocketeer pockets. Certified axial chambers
carry individual clipped references. Provider-wide context adoption, additional
support capabilities and versioned interchange remain open.
The provider-output delivery below is historical and remains independently
usable; broader provider work is paused. No runtime gate is closed by this audit.

Scheduling update (2026-09-30): these are deferred public-model gates, not global
prerequisites for external results. The current priority is
[provider-specific pocket outputs](provider_pocket_output_checkpoint.md), #65.
Its provisional contracts reuse only the needed existing adapter evidence;
they do not claim canonical Topography admission or consolidate DFND.

## 1. Starting evidence

| Area | Implemented foundation | Remaining public contract |
| --- | --- | --- |
| Topography registry | Mapping, feature indexes, atomic add/replace/rename/remove/copy. | Context/support ownership and coherent participant/relation/evaluation references. |
| DFND geometry/query | Frozen mesh configuration/query, contextual keys, recoverable tetrahedron/face support. | Neutral public references and snapshot/invalidation obligations. |
| DFND naming | Derived topology family and catalog-based promotion; accessible atoms and interface descriptors. | Formal classification/support descriptors and explicit native-versus-provider admission. |
| Hierarchy | Dimension-restricted 0D/1D children of 2D features. | Typed relations, 2D subregion containment, interface associations and supported realizations. |
| Interfaces | Bank-based promotion and explicit-label extraction prototype. | Public molecular participant integration; localization and mixed-feature promotion where justified. |
| Provider evidence | Recoverable ProviderRun artifacts and ExternalMeasurement definitions/units. | Capability declarations and generalized native/independent evaluations. |
| Dynamics | Pairwise matching and track/event helpers in `dfnd/lineage.py`. | Public collection ownership, correspondence policy and scientific validation. |

Code evidence: `topomt/topography/Topography.py`, `topomt/features/BaseFeature.py`,
`topomt/dfnd/api.py`, `components.py`, `config.py`, `identity.py`, `lineage.py`,
and `topomt/provider_output.py`. Reading those modules establishes implementation
presence, not a passing current product matrix. Older prose saying the entire
kernel/catalog refactor or all lineage code is absent is not current evidence.

## 2. Bounded gates and dependencies

| Gate | Owner | Depends on | Closure evidence |
| --- | --- | --- | --- |
| G0: conceptual decision | [#59](https://github.com/uibcdf/topomt/issues/59) | Repository/issue review | Normative contract, adversarial scenarios, discoverable documentation and checked reporting lifecycle. |
| G1: analysis context and spatial support | [#60](https://github.com/uibcdf/topomt/issues/60) | G0 | Typed/schema decision, native and incomplete-provider examples, identity/invalidation and compatibility tests. |
| G2: participants and typed relations | [#61](https://github.com/uibcdf/topomt/issues/61) | G1 | Molecular/bank distinction, endpoint validation, overlapping incidence, honest interface association and atomic lifecycle tests. |
| G3: contextual evaluations | [#62](https://github.com/uibcdf/topomt/issues/62) | G1, G2 | Evaluation schema, atomic-distance contacts and geometric occupied-volume/fraction calculations with independent accuracy and historical-pose tests. |
| G4: provider admission and capabilities | [#63](https://github.com/uibcdf/topomt/issues/63) | G1; G2/G3 for relevant capabilities | Route-specific declarations, reported/inferred classification tests and explicit incomplete-support behavior. |

G4's inventory and admission design can proceed alongside G2/G3. Runtime use of
a relation or evaluation capability waits for its corresponding gate. The first
implementation within this deferred route is G1; no registry class zoo or blanket engine rewrite precedes
its type/schema and compatibility decision.

Every runtime slice follows test-first development. Its issue must name the
concrete pytest guard once implemented; normative design alone cannot close a
runtime gate. Each slice documents changed public behavior and schema/API
stability, passes its focused checks, and reports applicable hosted evidence.

## 3. First implementation slice

G1 must settle a small concrete schema for input context, source occurrence,
support reference and availability. Resolve snapshot/revision ownership and
local-to-source atom maps first. Keep implementation-specific primitives under
their engine namespace and expose neutral support access.

The snapshot decision must state what input evidence is retained or recoverable
and prevent a later live-input mutation from retargeting completed findings.
Define the `molecular_system` setter's behavior and the migration of direct
`features` dictionary mutation; preserving read access does not exempt writes
from registry validation. Test selected atom maps in nontrivial source order.

Distinguish geometry-input/mesh identity, probe-query identity and classification
derivation. Probe changes may reuse a compatible mesh; reporting changes and
catalog thresholds must not rewrite structural support. G1 owns the shared
minimum support/availability vocabulary used by G4, avoiding parallel schemas.
Exact tetrahedron recovery alone does not grant a physical-volume capability.

Start with one DFND concavity and its Mouth, plus an actual provider fixture
whose spatial geometry is incomplete. Test equal lining with different support,
probe/input changes, reporting-independent geometry identity, and the behavior
of an unavailable operation. Preserve existing `Topography` Mapping and imports.

This is a schema/admission migration, not an opportunity to rename every feature
class or change `get_topography()`'s default method. Compatibility projections
remain explicit. Public classes and call signatures are chosen at this gate,
not inferred from the conceptual entity names.

## 4. Interface and evaluation adoption

G2 stores molecular participants and interface associations even where the
native bank criterion misses a tight dimer. It preserves criterion provenance
and separate molecular/geometric counts. A relation can carry an unavailable or
provisional realization; it cannot claim canonical localized geometry from
whole-component membership alone.

Start with typed `part_of` containment and the current boundary/point links,
plus interface associations referencing at least two participants. Document
endpoint roles, direction, arity and evidence for these kinds before adding
general adjacency or overlap relations. Keep current connector restrictions;
validated 2D containment uses the new relation path. Declare one canonical owner
and derive the compatible parent/child views from it.

Explicit declarations and inferred associations carry different evidence states.
Test that participant registration without criterion-satisfying evidence does
not infer an interface. Preserve separate bank-based and molecular criteria,
including thresholds and negative outcomes; user labels cannot overwrite the
native bank descriptor. Shared atoms and overlapping selections remain explicit.

G2 does not close research-grade bare-interface localization or chamber/mixed
feature promotion. Before implementing either, open its own bounded scientific
issue with region definition, fixtures and acceptance tolerances. Its eventual
implementation must satisfy the conceptual contract and native catalog maturity
policy. Experimental localization does not become canonical through registration.

G3 closes only after its evaluation schema and both bounded calculations work:

1. Atomic-distance contacts between a feature's explicitly declared delimiting
   atoms and participant atoms, using an explicit length cutoff. Preserve pair
   identities and deduplicate union totals under shared participant membership.
   This quantity does not imply buried surface area or site-volume occupancy.
2. Geometric occupied volume and fraction for one DFND resident region. Define
   `T` as the union of resident tetrahedra, `A` as the union of all reference-input
   vdW balls reaching T, and `Omega = T minus A`. For participant volume
   `B = union(participant_vdw_balls)`, compute `vol(Omega intersect B)` and divide
   by `vol(Omega)` only when that denominator is positive. Record both radius
   models. The balls are not probe-expanded; this is empty-space occupancy in a
   query-selected region, not probe-center accessibility or contact-weighted
   AlphaSpace2 occupancy. Additional region models remain separate capabilities.

Both calculations initially support a single nonperiodic frame with recorded
alignment. Before implementing the volume estimator, document its method,
absolute/relative acceptance tolerances and uncertainty or convergence evidence.
Use independent analytic fixtures and test zero/partial/full occupancy and
overlapping participant unions. Numerical estimates are not relabeled exact.
A provider-formula reproduction keeps its method identity and original versus
independent values; it does not substitute for this geometric-volume gate.

A completed evaluation records its input pose. Moving B0 to B1 prevents reuse
for B1, preserves the historical B0 evaluation and unchanged reference geometry,
and requires a new evaluation or an explicit not-computed state. Moving an atom
included in the assembly's geometry input instead requires a new geometry
context. Schema-only storage, contacts alone, or placeholder occupancy values
cannot close G3.

The adversarial matrix in the conceptual contract is the shared acceptance
inventory. Select bounded cases per gate; do not claim all cases are already
validated because their native prototype tests exist.

## 5. Provider integration and existing work

[Third-party result preservation/parity](third_party_results_plan.md) remains
owned by [#19](https://github.com/uibcdf/topomt/issues/19) and its measurement
issues. G4 supplies semantic admission to that work. It does not reset its
percentage, waive original-output parity, or equate differently defined metrics.

AlphaSpace2's original wrapper now accepts an optional binder and preserves its
additional input artifact. The last sentence in issues #31–#34 describing binder
support as absent is historical. Their independent calculation, two-structure,
partial/zero-contact and zero-denominator acceptance remains open.

CASTp aggregates retain multiplicity under #51–#52; pyCASTA representative points
and ranking definitions remain under #36/#40. These are examples where an
adapter must preserve provider semantics rather than satisfy a canonical label
by inventing geometry or changing a definition.

The [native provider-method review](native_methods_plan.md) still follows the
external-result gate. DFND remains a separate native method with its own
scientific validation. Original-provider addon adoption is now owned by
[the viewer checkpoint](provider_output_viewer_checkpoint.md), #66. Broader DFND
viewer work remains separate; viewer availability does not determine these
core conceptual contracts.

## 6. Evidence and documentation maintenance

Agent-facing tests use `pytest --receptor=llm`; hosted suite tests retain their
normal selection and configured CI profile. Inspect relevant runs with
`gh run-receptor`; use its documented native fallback for missing evidence.
Keep local checks, hosted commit SHAs, design completion, provider parity and
release/matrix claims distinct.

Update the architecture entry point and contract when a gate becomes
implemented. Preserve historical checkpoints and archived decision records;
append a correction or precedence note rather than rewriting old evidence as
current success. Queued implementation reports follow `reporting_protocol.md`.
