# DFND notebook laboratory checkpoint

## Implementation progress for the two plans

**2026-12-22.** The indicator counts completed stages or studies. Each row
in its plan's delivery table has equal weight and earns one unit when its
acceptance criteria have reproducible evidence. Partial work is listed
separately. The percentage measures deliveries, each of which can take a
different amount of work. Update the evidence when a control passes and the
count when a delivery is accepted. If the scope changes, record the new
denominator and the reason.

| Plan | Complete | Progress within an open delivery |
| --- | ---: | --- |
| [DFN geometry, features and motifs](feature_and_motif_development_plan.md) | **6 of 6 stages (100%)** | The [stage 6 closeout](stage_6_closeout.md) covers the declared static synthetic panel, public family interpretation, certified axial chamber registration, and measured ambiguity for supplied nonaxial windows. Wider admission and catalogue refinements retain separate acceptance checks. |
| [Thermodynamics and kinetics of a probe on a fixed DFN](probe_thermodynamics_and_kinetics.md#how-to-carry-the-study-into-benchlab) | **3 of 5 studies (60%)** | [Equilibrium weights #182](../archive/dfnd_probe_configurational_weights.md#resolution-22-december-2026), [first passage in graph steps #183](../archive/dfnd_patch_first_passage.md#resolution-22-december-2026) and [the in-hull funnel #184](../archive/dfnd_in_hull_funnel.md#resolution-22-december-2026) passed the synthetic controls. The [finite-band study #185](../pending_proposals/dfnd_probe_diffusive_clock.md#first-departure-from-a-finite-entry-band-22-december-2026) reproduces the Cartesian whole-tube times by composing local departure laws. Transport on arbitrary strict DFN regions and maximum-caliber predictions retain open criteria. |

The [spatial itinerary](spatial_characterization_itinerary.md#order-of-work)
orders wider geometry experiments and identifies the measurements the
five probe studies can reuse. These follow-ups have their own acceptance
criteria.

The [complete static DFND-to-Topography route](../topography_implementation_route.md#complete-the-static-dfnd-to-topography-flow)
tracks the wider delivery through registration and readback. It starts with
nested wet features and continues through wet classification, support and
relations, dry and mixed features, and chemical and molecular use.

The immediate priority is static geometry. The second plan also uses fixed
atomic coordinates while the probe moves. Changes of molecular conformation
across trajectory frames, conformational MSMs and adaptive sampling have a
[separate itinerary](dynamic_topology.md) and lower priority.

### Stage 5 evidence and remaining decisions

| Part of stage 5 | Verified scope | Follow-up |
| --- | --- | --- |
| Depth tree | [Graph regressions](../../tests/test_bottom_up.py) recover equal peaks, tied passes and simultaneous joins. The [five-node tube](tube_core_fields.md) distinguishes its depth plateau from two capacity peaks. | Preserve this baseline in the junction comparison. |
| Routes and bypasses | [Fixed-endpoint cuts](point_passage.md) distinguish a direct passage, a bypass and a returning arm. The [side-root panel](inferred_side_roots.md) locates the two return attachments and both single-gate variants, measures branch extent and abstains on the bend. The [toroidal control](toroidal_circuit.md) verifies winding on its specified support. | Reuse the measured attachments and scale when reviewing a result on the parent. |
| Surface passes | [The wall control](surface_pass.md) locates both passes on the designated surface. [The detached-wall control](interior_wall_join.md) supports a wet connection between the basins while excluding a wall-layer connection at the stated tolerance. | Keep the measured scope and the supplied supports explicit when reviewing a surface motif. |
| Spatial junctions under [#179](https://git.uibcdf.org/MolI/topomt/issues/179) | The [bounded comparison](junction_decision.md) qualifies the two Y and three dogleg captures. The crossing and linked pair have [inferred cuts](inferred_junction_boundaries.md). Both [staggered chambers](terminal_incidence.md#what-the-transfers-establish) preserve the named exterior incidence and retain alternative physical extents. | Preserve the unresolved geometry outside those scopes. |

The declared scientific delivery is accepted on this panel at the
tested scales. The [separate shared-edge relation](../pending_proposals/dfnd_shared_component_edges.md)
under #181 retains its own acceptance tests. Transfer to different
geometries and the public interface retain their tracked scope.

The stage 6 [public review](wet_feature_delivery.md#5-deliver-each-accepted-result-from-a-feature-id)
can expose a qualified motif with its extent and uncertainty on the parent.
A separately registered child requires a supported relation under
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

## Where to resume implementation

### Static handoff after the synthetic catalogue — 1 January 2027

All **72 distinct catalogue profiles** now have a study. The
[static acceptance checks](static_projection_gates.md) distinguish
input coverage from acceptance of feature shape, spatial extent,
atom roles and chemistry. Use the
[static handoff](../topography_implementation_route.md#ten-milestones-for-the-static-handoff)
to review which observables transfer to the matched 1CRN, 2LYZ and
2PK4 molecular panel under [#188](../pending_proposals/dfnd_comparable_observables.md).
The new [static molecular panel](static_molecular_panel_2027_01_01.md)
records the first matched observables, the independently bounded
lysozyme paths and the deposited 2PK4 ligand-position control.
Use the limits of each observable when planning its next transfer.

* The [molecular provider panel](molecular_provider_panel_2027_01_01.md)
  verifies the OpenCASTp inventory of the 95 original server archives and
  executes five systems with DFND, OpenCASTp, original fpocket and the
  available CASTp3 and CASTpFold records. It includes exact point and hull
  checks for different mouth counts and separates spatial correspondence
  from equivalence of a complete region.

* The [twenty-system extension](molecular_provider_expansion_2027_01_01.md)
  adds original AlphaSpace2 and Pocketeer to the matched molecular panel.
  Each receipt traces sampled centers to the original pocket, checked
  probe fit and the registered DFND feature when available.

* The [2PK4 exit study](../../docs/content/benchlab/molecular/2pk4/exit_comparison.md)
  follows the three discrepant OpenCASTp channel calls on the same frozen
  input. The validator independently checks paths from all seven reported
  mouths to a common hull exit and records positive connections among
  DFND hull patch witnesses. The subsequent [matched 2PK4 comparison](../../docs/content/benchlab/molecular/2pk4/matched_regions.md)
  resolves the separation of the other 12 hull openings on that frame.
  On the 630 protein atoms with either ProtOr profile, two local
  OpenCASTp pockets share a verified DFND parent. Keep the parent
  connection and the question of local subdivision separate when
  interpreting the ligand-position control.

* The [1STP comparison](../../docs/content/benchlab/molecular/1stp/matched_regions.md)
  checks the 901 protein atoms with the same three radius profiles.
  At 1.4 Å the second local opening at biotin changes permeability.
  The independent reference confirms one connected hull opening on
  the parent in each run. Use the [case and replay](molecular_provider_panel_2027_01_01.md#matched-1stp-audit-under-188)
  when testing local subdivision and radius sensitivity.

* The [fixed-start 2LYZ comparison](lysozyme_escape_and_mole_2027_01_01.md)
  verifies two independent escape intervals and replays MOLE
  origin, point-pair and axis queries. The native result follows
  exact coordinates. The original provider outputs retain their
  own search settings and include a nearby moved-origin profile.

* The [source inventory](static_projection_gates.md#benchlab-and-catalogue-inventory)
  accounts for 73 PDBs and 72 distinct profiles. The historical
  thin-tube alias uses the canonical argon study.
* The [spikes and interfaces](catalogue_relief_interfaces_2027_01_01.md)
  add eleven checked captures, nine wet parents and 36 openings.
  Both spikes become dry at 4 Å with a rank-two retained base.
  The intermediate gap has a five-cell dry bridge alongside a wet
  channel. Each of the two cavities in a shared bank has walls from
  both declared participants, with zero and one mouth respectively.
* The [ten layer and packing checks](layer_controls_2026_12_31.md) cover
  53 regions and 41 openings across eight installed results. The concentric
  walls have eight enclosed regions. In loose packing a single channel
  yields a pocket and a void at the larger probe. Preserve exact points
  when identifying earlier owners. The general proof limits are unchanged.
* The [ten shell checks](shell_controls_2026_12_31.md) pass for
  26 strict captures, including aperture splits, separate thresholds
  for closure and loss of occupancy, face-connected dry graphs and
  installed readback. At the five catalogue probes the wall and
  contactable lists agree with the exact wall sites. Tetrahedron
  support alone misses many of them. Keep detailed area and contact
  work separate in performance measurements. The proposed consumer
  optimizations in [#38](https://git.uibcdf.org/MolI/topomt/issues/38#issuecomment-23871)
  and [#198](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23870)
  await independent review of full contact records and timings.
* [AlloMT's native fpocket4 timing request #206](https://git.uibcdf.org/MolI/topomt/issues/206)
  has a frozen launch and stage journal at AlloMT `c0d09c80`.
  Treat this separately from DFND and the future protein comparison.
  No ranking completed in the reported 60 s budget.
* The [preceding depression checks](depression_controls_2026_12_31.md)
  cover three new inputs, the matched groove, a fold continuation,
  the competing lower-well cuts, boundary atoms, dry graphs, T-Ruxy
  and an installed replay. The strict family stays `Pocket` across
  all four base cases. Escape, depth and width tell different stories.
  Keep the nonunique subpocket on the parent. Revisit whole-feature
  classification with the maintainer before changing promotion.
* The [interior sections](fold_section_protocol.md) qualify two short
  transfers through the same folded opening at 1.1 Å. At 1.4 Å the two
  edge intervals disappear while one mouth remains. Preserve the distinct
  support, wall and contactable atom sets when extending these sections.
  Whole-feature assignment and branch dominance remain open.
* [Separated gates #189](../archive/dfnd_separated_gates_comparators.md)
  and [2LYZ #190](../archive/dfnd_2lyz_mouth_comparison.md) closed with
  case-specific tests. The [3PGF pilot #204](../pending_proposals/paired_site_access.md#deposited-3pgf-control-31-december-2026)
  verified both ring centroids in both deposited views at 1.0 and
  1.4 Å. Keep wall contacts, participant assignment and transformed
  structures open. A cleared ray cannot establish ligand passage.
* [T-Ruxy #13](truxy_owner_receiving_2026_12_31.md) remains isolated
  with a pinned binary and SciPy/Qhull. The [independent replay](truxy_factor_review_2026_12_31.md#fresh-process-replay)
  checked 32 archived trials and nine fresh processes with #19 and #16
  separately over #13. All nine preserved graph and public evidence
  through reload. The [supplier's balanced panel](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-23779)
  is available for independent review. Keep the defaults and isolate
  combined and affine variants. The T-Ruxy team owns
  `/fast_data_2/MolI/topomt/local_data/benchlab/truxy-factor-2026-12-31/REPLAY.md`
  through independent reception or review on 15 January 2027.

#### Local checks for this increment

The [shell replay](shell_controls_2026_12_31.md#installed-replay) covers
the clean source at `5c263516`, its isolated wheel and the matching
stock companion. There are 26 cuts and five detailed contact checks.
The shared environment remains unchanged.

* 65 checks passed in 14.75 s with pytest-receptor, process peak
  368,752 KiB. Run the three `devtools/tests/test_shell_*.py` files,
  `devtools/tests/test_synthetic_profiles.py`,
  `devtools/tests/test_static_morphology_closeout.py`,
  `devtools/tests/test_dfnd_synthetic_catalog.py`,
  `tests/test_reporting_protocol.py` and `tests/test_comparative_findings.py`.
* 41 additional tests passed in 40.44 s, peak 345,568 KiB. Run
  `tests/test_benchlab_reader.py`, `tests/test_benchlab_public_topography.py`
  and `tests/test_feature_atom_contacts.py`.
* The strict HTML build with one worker and notebook execution off
  took 139.23 s, peak 595,564 KiB. Missing extensions came from the
  local Conda cache. The two-cap example ran against source and wheel.
  The full suite, support matrix and publication remain separate.

#### Previous local checks for the depression studies

Linux, Python 3.14.10 in `MolI_dev@3.14`, one worker and one numerical
thread. The [installed record](depression_controls_2026_12_31.md#installed-replay)
includes the wheel identity, limitations and measured memory.
The three new BenchLab examples ran outside the checkout against
that wheel using the PDB downloads from the HTML build. Their printed
outputs matched exactly. The funnel took 6.89 s, the deeper cone
64.56 s and the two nested cuts 21.74 s. The examples include
post-processing. Keep these separate from detector timings.

* 85 directed tests passed in 30.79 s with pytest-receptor, process
  peak 352,840 KiB. Files under `devtools/tests/` were
  `test_depression_sections.py`, `test_depression_install.py`,
  `test_fold_course.py`, `test_fold_sections.py`,
  `test_synthetic_profiles.py`, `test_static_morphology_closeout.py`,
  `test_dfnd_synthetic_catalog.py` and `test_truxy_factor_review.py`.
  The group also included `tests/test_escape_cover.py`,
  `tests/test_comparative_findings.py` and `tests/test_reporting_protocol.py`.
* Ruff lint and format, targeted mypy with imported modules skipped,
  offline comparative findings and the development report indexes
  passed. Sphinx built HTML with one worker, warnings as errors and
  notebook execution off in 117.26 s, peak 581,848 KiB. Missing
  documentation extensions came from the local Conda package cache.
  Checked the index links and downloads for all five affected units.
* Full CI, the installed Python matrix, notebook execution and live
  publication remain separate. No change to the default provider,
  strict graph, public registration or shared environment.

#### Validation on the source tree through 80fb8c8f

Linux, Python 3.14.10, one worker and one numerical thread. Run the
following pytest groups separately from the project root. Paths without
a directory are relative to `tests/`. Paths prefixed with `devtools/`
are relative to the project root.

| Scope | Test files | Result | Elapsed | Peak RSS |
| --- | --- | --- | ---: | ---: |
| Mouths and inventory | `devtools/tests/test_fold_sections.py`, `test_folded_mouth_frames.py`, `devtools/tests/test_synthetic_profiles.py`, `devtools/tests/test_static_morphology_closeout.py`, `test_reference_validator_larger_systems.py`, `devtools/tests/test_dfnd_synthetic_catalog.py` | 36 passed | 32.73 s | 368,288 KiB |
| Matched evidence, tracking and provider | `devtools/tests/test_matched_passage_evidence.py`, `test_reporting_protocol.py`, `devtools/tests/test_paired_pdb_access.py`, `devtools/tests/test_truxy_owner_receiving.py`, `test_benchlab_tube_reference_comparison.py` | 18 passed | 11.03 s | 312,812 KiB |
| Historical controls | `test_tube_study.py`, `test_wide_tube_study.py`, `test_dumbbell_study.py` | 19 passed, 6 strict expected failures | 29.21 s | 324,056 KiB |

The six archived `shared_faces` tube profiles match their own certified
region and opening counts. The six expected failures exercise
`local_capacity`. Four exhaust the arrangement budget
([#135](../pending_proposals/dfnd_tube_boundary_budget.md)), one needs
the large-probe exclusion policy
([#136](../pending_proposals/dfnd_tube_all_atom_receiving.md)), and one
retains the critical-section ordering question
([#139](../pending_proposals/wide_tube_boundary_numerics.md)).
Keep the [issue mapping](../ISSUE_TRACKING.md) when reading their old IDs.

Ruff lint and format, scoped mypy, report indexes and comparative
findings passed. The three new examples ran with their downloaded PDBs
in clean directories. The full HTML build passed with warnings fatal,
one worker and notebook execution disabled. Missing Sphinx extensions
were imported temporarily from the local Conda cache. The rendered
links, PDB bytes and fold download were checked. Full-suite CI and a
clean installed replay of the matrix remain pending.

### Mouth support, static readback and the molecular pilot — 2026-12-31

The [delivery checkpoint](mouth_extent_and_molecular_pilot_checkpoint.md)
records exact aperture charts, local extent readback, the static gate
evidence and the three molecular controls. Begin with the open
synthetic obligations when changing shape admission. The conditional
protein studies already qualify the stated locations and routes.

The [27 December T-Ruxy audit](truxy_performance_audit_2026_12_27.md)
records the isolated eight- and ten-patch replays, the ordered section
experiment and the next native calculation to evaluate. The default
provider, production code and study sequence below remain unchanged.

### Automatic windows on the two bends

The [automatic window comparison](../../docs/content/benchlab/synthetic/tapered_oblique_trench/inferred_windows.md)
infers the course from a rectangular hull face carrying the mouth
and requires agreement
across three direction scales. Both bends recover the entire middle
halves of the withheld prisms in both partitions. The farther narrow
end stays outside the groove and the elbow witness remains
unassigned. The independent transition has overlapping width and
depth bounds. Its five isolated votes are too short to qualify a
run. Extend the mouth frame before using the automatic route on
a pocket whose opening needs several faces.

### Fixed-course transfer to the oblique taper

The [fixed-course comparison](../../docs/content/benchlab/synthetic/tapered_oblique_trench/index.md)
transfers a fixed physical window to a different bend with an
oblique widening arm. The original and refined partitions agree
on each assigned volume and the opening incidence. Both recover
the full clear reference boxes. The oblique pocket has 419.96 Å³
assigned to the cleft window, 1315.77 Å³ to the groove window and
1464.45 Å³ left unassigned across the turn and ends. The live
readback combines public `Topography` partition and route queries
with trusted BenchLab observations. It preserves that evidence in
a restored, renamed capture under pm. The automatic comparison above
subsequently qualifies window discovery on these two bends and
abstention on the transition.

### Whole-pocket volume around the unequal-arm bend

The [extent comparison](../../docs/content/benchlab/synthetic/bent_trench_width/extent.md)
accounts for every part of the parent. The two ends and the
elbow have distinct unassigned groups inside the hull, all
meeting the original mouth. Adding two cuts introduces 2.44%
overlap and a false 7.92 Å³ groove claim at the narrow end.
With a half-probe-radius margin around the turn, the cleft,
groove and unassigned shares are 19.92%, 53.87% and 26.22%.
Both reference prism coverages reproduce, and the elbow group
grows by 82.61 Å³. The two station sets agree within each
layout. The fixed-course transfer above follows up with physically
specified stations that are independent of the added cuts.

### 30 December 2026 transfer to a bend and internal necks

The [transfer comparison](../../docs/content/benchlab/synthetic/trench_and_recess/irregular_transfer.md)
uses local secants to cut the two ends of the original unequal-arm
trench. Each cut gives two pieces that meet the same original mouth.
The perturbed lateral recess retains one enclosed descendant at
1.5625 Å. Inference recovers its oblique neck plane, and the base
and enclosed volumes fall within independent bounds. The second
recess tilts the two outside walls so the neck has no parallel
hull face. A single plane from 56 Delaunay triangles passes the
same section checks and recovers the withheld neck exactly.
The whole-pocket comparison above follows the separate question
of competing shape extents around a bend.

### 30 December 2026 inferred trench ends and recesses

The [inference panel](../../docs/content/benchlab/synthetic/slotted_trench/trench_end_inference.md)
places two terminal cuts on each regular open trench and witnesses
detours to the original mouth. The ends lose fit with closure and do
not form separate cut components. Native inclusions at 0.9375,
1.09375 and 1.25 Å guide the selection of the three independently
checked recess cuts. They recover one lateral or two reflected
interiors with matching volumes and one original mouth. Transfer
the selection to an irregular or bent case before public admission.

### 30 December 2026 trench ends and residual fit

The [end-wall study](../../docs/content/benchlab/synthetic/slotted_trench/trench_ends.md)
extends the supplied course by 0.9375 Å at each end. Its slab contains
95.44–95.93% of the parent volumes. Two bands outside the slab reach
the original opening. The additional distal bands have detours into
those bands, and their free volume disappears when their entire cut
closes. The lateral and paired controls each retain 48.043 Å³ in every
recess at neck closure. Preserve the equality case and paired symmetry
as controls when proposing a course or separator automatically.

### 30 December 2026 static projection checks

The [static gates](static_projection_gates.md) now link the wet
morphology admission panel and a source inventory for the synthetic
collection. The shallow trench has no strict interior clearance
maximum above the base probe. The deep and equal-depth controls trap
a larger probe. The central shape strips leave 21–22% of the parent
volume beyond their end planes. The public atom roles and scoped dry
and mixed registrations pass their readback checks. Whole-shape
admission and complete profile reconciliation remain open.

### 29 December 2026 recess identity across radii

The [recess lineage study](../../docs/content/benchlab/synthetic/trench_and_recess/recess_lineage.md)
preserves one recess in the lateral case and two in the paired case
through the exact contact radius. The parent splits in the native
lineage, and complete closure of each neck plane proves spatial
inclusion in the corresponding previously delimited piece. The
common course retains its original mouth. Use these results and
standalone groove and cleft controls to review feature relations.
The contact residual of 0.762 Å³ is still in the exposed pocket.

### 29 December 2026 inferred lateral neck

The [inferred-neck experiment](../../docs/content/benchlab/synthetic/trench_and_recess/lateral_neck.md)
selects the same separating patch as the independent reference at
the two open radii. The full-component check rejects the two lower
passes with a bypass and the full divider with two exposed parts.
At exact contact the regular single-probe search selects a different
cut inside the remaining pocket. The original recess is a separate
void. Use this distinction to test [identity across radii](wet_morphology_hierarchy.md#inferred-separator-and-identity-across-radii)
before promoting the cut to a pocket or groove boundary.

### 29 December 2026 lateral-recess transfer

The [lateral-recess comparison](../../docs/content/benchlab/synthetic/trench_and_recess/lateral_support.md)
transfers the transverse-support rule at two open probe radii
and checks closure at 1.25 Å. With the known neck plane, both
station sets preserve the full trench prism and leave the
recess separate. With only the two end planes, the verified
recess witness remains within the course part. At contact the
public readback preserves the original exposed mouth and a
new enclosed void on the recaptured geometry.

The inferred-neck checkpoint above supplies the follow-up without
the known neck position. The [decision record](wet_morphology_hierarchy.md#transfer-to-the-lateral-recess)
preserves bypass, ambiguous cuts and the contact closure as controls.
See the [verification](documentation_checkpoint.md#lateral-recess-transverse-transfer-2026-12-29).

### 29 December 2026 transverse support on the unequal-arm bend

The [transverse-section comparison](../../docs/content/benchlab/synthetic/bent_trench_width/transverse_support.md)
recovers the omitted cleft prism and excludes the groove's far-end
assignment with both station sets and both plane layouts. The
stricter sampled rule gives 21.02% cleft and 55.84% groove volume.
Retain the [verification](documentation_checkpoint.md#bent-trench-transverse-support-2026-12-29)
and the [acceptance controls](wet_morphology_hierarchy.md#transverse-support-on-the-unequal-arm-bend)
into the lateral-recess transfer above before deciding a
general support rule.

### 29 December 2026 traversed sections on the unequal-arm bend

The [section-chain comparison](../../docs/content/benchlab/synthetic/bent_trench_width/sections.md)
checks the original four and a refined six planes on the same
1.25 Å capture. Tracking the exact crossed patches excludes the far
end of the narrow arm from the groove. Adding the two interior
planes leaves the groove share stable but loses 5/54 of the known
clear cleft prism. The lost slice has a certified transverse route
to the cleft course. Read the [verification record](documentation_checkpoint.md#bent-trench-sections-2026-12-29)
and the [decision](wet_morphology_hierarchy.md#where-a-traced-chain-falls-short).
The transverse comparison above follows the connected patches
missed by the longitudinal chain.

### 29 December 2026 coverage on the unequal-arm bend

The [coverage study](../../docs/content/benchlab/synthetic/bent_trench_width/coverage.md)
replays the two longitudinal bands on the same captured parent.
DFND and the independent bounds agree on total volume, total
opening area and all nine sector volumes. The overlap is
6.64% and the part outside both bands is 22.38% of free volume.
One band reaches across the other arm's far end by projection
alone. Read the [decision](wet_morphology_hierarchy.md#the-spatial-reach-of-the-two-runs)
and [verification](documentation_checkpoint.md#bent-trench-coverage-2026-12-29).
For delivery 2, the next test is to compare the plane reach with
an extent that follows connected, measured cross sections and
keeps competing claims visible.

### 29 December 2026 unequal-arm bend

The [held-out bend](../../docs/content/benchlab/synthetic/bent_trench_width/index.md)
recovers the cleft-like and groove-like arms at all three window
sizes. Both reach one registered mouth. A certified detour goes
around the elbow, while the chord between the same two stations is
blocked. The local reader retains both supported runs and the five
unresolved spans across save, reload and rename. The
[decision record](wet_morphology_hierarchy.md#a-held-out-elbow-with-two-shapes)
keeps this evidence available for delivery 2 before the decision
about the extent required for a whole-feature description. Follow
the [verification record](documentation_checkpoint.md#unequal-arm-bend-2026-12-29).

### 29 December 2026 directions and same-face connections

The [slotted trench follow-up](wet_morphology_hierarchy.md#direction-and-depth-below-the-openings)
recovers a supported interior groove run at every radius across
three secant window sizes. Both ends still contain unresolved spans.
The longest window fails in the deep trench at the largest radius,
and the shallow bend keeps its different terminal directions.
Use the follow-up above for an independent bend and width change.
The folded carrier retains its own applicability test and a
planar run still leaves whole-feature admission open.

All 15 pairs of windows on the slot connect within 0.3125 Å below
their common face. The two coplanar mouths of the open U require
about 5.9169 Å of descent. Both controls support keeping mouth
incidence and connection depth available for review before any
catalogue decision. See [verification](documentation_checkpoint.md#trench-direction-and-window-depth-2026-12-29).

### 29 December 2026 slotted trench

**Review the route and the six-window interpretation with the maintainer
before changing DFND or promotion.** The [predeclared transfer](slotted_trench_controls.md)
and [results](../../docs/content/benchlab/synthetic/slotted_trench/index.md)
are complete for four planar models and three probe radii. The
[decision record](wet_morphology_hierarchy.md#transfer-to-a-slotted-trench)
explains what transfers to this panel. Delivery 2 remains open.

* The [reference](../../devtools/benchlab/slotted_trench_reference.py)
  at `db6c6ca4` and [paired replay](../../devtools/benchlab/slotted_trench.py)
  at `45b2758d` agree on connectivity, ownership, volumes and routes.
  The slot changes from one opening to six and then none. At
  1.25 Å the central path fails and all six displaced paths work.
  The current `Channel` has all its mouths on one face. Keep all
  six physical openings even if the interpretation changes.
* The [shallow course](../../docs/content/benchlab/synthetic/slotted_trench/index.md#what-if-the-route-is-inferred)
  has a short transverse step. The transverse measurement follows the
  trench, setting the largest width bound. Only the middle radius
  retains the central run and both ends remain unresolved. The
  supplied strip supports a groove candidate at every radius. The
  deep course supports a cleft candidate throughout. The equality
  control retains uncertainty. See [verification and costs](documentation_checkpoint.md#slotted-trench-2026-12-29).
* The follow-up above tests how to distinguish a short sideways step
  from an actual bend, and separate through-channel morphology from
  connectivity between openings on the same face. Preserve the fixed
  replays as controls and reserve fresh geometry for any revised decision.

### 29 December 2026 paired entrances

The [four earlier controls](trench_and_recess_controls.md) and their
[joint decision](wet_morphology_hierarchy.md#decision-after-the-four-trench-controls)
preceded the slotted trench review.

**Completed the [symmetric pair](../../docs/content/benchlab/synthetic/trench_and_recess/paired.md).**
The [independent reference](../../devtools/benchlab/paired_recess_reference.py)
at `5a37234d` fixes the longer 232-site box at all four radii.
The [replay](../../devtools/benchlab/paired_recess.py) at
`e6ffad62` compares each reflected end with the other end on the
same capture. The [cross-control tests](../../tests/test_paired_entrances.py)
also match both ends to the original terminal recess by physical
position. See the [verification record](documentation_checkpoint.md#paired-entrances-2026-12-29).

* Both small probes reach the two ends through one connected region
  with one exterior opening. Blocking any single tested entrance
  preserves escape from the other end. At 0.9375 Å the neck cuts
  assign 80.295 Å³ to each end and 306.947 Å³ to their shared
  approach. The shared approach contributes once to the total.
* The two gates close at exact contact at 1.25 Å. Both interior
  centers still fit. The capture has two independent `Void` records,
  one open `Pocket` and one `Mouth`. At 1.328125 Å overlap replaces
  contact at both gates and the same inventory persists.
* The 61 middle and 32 + 32 interior wall sites give 117 distinct
  atoms. Each neck shares four sites. The two sets of four are
  disjoint. Equal roles survive these tests. The entrance planes
  remain supplied alternatives, with no new public child IDs.

### 29 December 2026 larger terminal recess

**Completed the [larger terminal study](../../docs/content/benchlab/synthetic/trench_and_recess/larger_terminal.md).**
The [independent reference](../../devtools/benchlab/larger_terminal_reference.py)
at `09d63f6b` retains both center positions on both inputs. The
[paired replay](../../devtools/benchlab/terminal_recess.py) at
`2618b1eb` rechecks the small terminal capture on each backend and
compares the new approach routes with the terminal evidence in
`039f0bdb`.

* On enlarging the interior, the fit limit at the old center
  stays at about 2.703 Å. At the new center it rises from 1.25 to
  3.75 Å. The neck closes at 1.25 Å on both inputs. The new station
  is then excluded by contact on the old input and enclosed on the
  new one. At that radius the enclosed volume grows from 48.043 to
  161.716 Å³ and the open volume remains 229.557 Å³.
* Both open radii retain all seven supplied routes to the neck with
  the same capacities. Blocking any of the three tested passages
  removes every distal escape. At corresponding cuts the 61 trench
  wall sites agree in position and area. The enlarged recess has
  54 wall atoms. Four contribute to both sides, including after
  closure. Match sites geometrically before comparing indices.
* At 0.9375 Å the enlarged interior has 42.95–43.07% of the volume
  and 48.11–48.85% of the curved wall across cuts. Its relative
  wall share exceeds its volume share in all six open partitions.
  Neither comparison reverses the ranking or assigns a principal
  role. A localized escape restriction remains relevant even on the
  smaller side. See [verification](documentation_checkpoint.md#larger-terminal-recess-2026-12-29).

### 29 December 2026 lateral recess

**Completed the [lateral comparison](../../docs/content/benchlab/synthetic/trench_and_recess/lateral.md).**
The [reference](../../devtools/benchlab/lateral_reference.py) at
`ba78d23b` checks the 233-atom model, four full inventories and six
recess boxes before the [paired replay](../../devtools/benchlab/terminal_recess.py)
at `039f0bdb`. Match physical sites by position on the trench and
by `(-y, x-2, z)` in pitches on the recess. Atom and graph IDs
remain local to their sources.

* The original opening has the same footprint on both boxes.
  At 0.9375 and 1.09375 Å each of the three cuts leaves the trench
  with all original escape and the recess with none. At 1.25 Å
  contact excludes the entire central plane. At 1.328125 Å the two
  outer stations also fail while a separate enclosed interior remains.
  The open region retains one Mouth at every radius.
* Portal area, side volume and total wall area bounds overlap with
  the terminal control. All 32 interior wall contributions match
  after the move. Of 61 trench wall atoms, 59 occupy common sites.
  Eight of those 59 have disjoint area intervals. The lateral atoms
  96, 117, 118 and 139 contribute to both sides at every cut and
  also after closure.
* The [straight approach test](../../devtools/benchlab/trench_approach.py)
  was added after the terminal observation and fixed before the lateral
  replay. Straight access to the neck center covers the entire chosen
  line for the terminal model and 57.03% then 38.26% for the lateral
  model. From either end the lateral case blocks every straight
  path to the free patch. Both turns through the middle work. The
  [reader checks](../../tests/test_lateral_entrance.py) distinguish
  this path effect from disconnection. It does not resolve dominance,
  extent, or a new public feature type. See the
  [verification record](documentation_checkpoint.md#lateral-recess-2026-12-29).

### 28 December 2026 terminal recess

**Completed the [terminal recess](../../docs/content/benchlab/synthetic/trench_and_recess/index.md).**
The [reference](../../devtools/benchlab/terminal_reference.py) at
`a927a865` precedes the [paired replay](../../devtools/benchlab/terminal_recess.py)
at `9442032f`. The 185-site model has one exterior opening at all
four probes. At 0.9375 and 1.09375 Å the two interior anchors
share one `Pocket`. At 1.25 and 1.328125 Å the exposed course
remains open and the recess becomes a `Void` of 48.043 and
41.872 Å³ respectively. At exact contact the two flanking points
still fit on opposite sides. At the largest probe both are excluded.

* The independent validator checked the four full boxes and six
  distal boxes. Each omitted site in a distal box is beyond reach
  or dominated by a retained site of equal radius. The artificial
  boundary supplies no original opening. All six sections at the
  two smaller probes separate a side with one exit from a side with
  none. All measured areas overlap the four-arc intervals. Only
  the center plane minimizes area among the three alternatives.
* Positive-area wall support includes 61 atoms along the approach
  and 32 beyond the neck. The same four contribute to both, even
  at closure. The original union has 89 distinct atoms. On moving
  the cut between the two outer stations, only these four change
  wall area on either side. Retain the selected extent and area
  by site when comparing any future chemical profiles.
* Both strict backends agree on the wet and dry records, positions,
  routes, openings, public features, partitions, areas and volumes.
  Per backend 355 node witnesses and 48 hull witnesses were checked.
  Each cut preserved the original registration. See the
  [verification record](documentation_checkpoint.md#terminal-recess-2026-12-28).
  No role, new public type or dominant child follows from this case.

### 28 December 2026 competing routes

**Completed the [selective passage comparison](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions.md).**
The [predictions](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions_protocol.md)
at `63bf79d3` distinguish a local cut on the middle plane from
limiting height throughout the region. The original and moved row
models have one physical opening each. Their lower halves have
zero, one or six windows per side at the two selected heights.
The artificial ceilings never count as physical exits.

* The [independent study](../../devtools/benchlab/pass_restriction_reference.py)
  at `69ccd035` uses all 17 atoms in the two original boxes, four
  capped boxes and sixteen sectors. Each sector is connected. The
  geometry checks both outer end faces, retains every original side
  window exactly once and resolves the volume of every component
  to absolute interval width at most `1e-9` nm³.
* The [public replay](../../devtools/benchlab/pass_restrictions.py)
  at `ad8cfa22` checks both original wall profiles including
  atom-to-region mappings, route clearance, horizontal gaps, both
  partitions, all 16 volume intervals and opening incidence. At the
  higher cut, both passes connect the same lower parts. Reopen or
  remove individual links before grouping neighbors. Only BenchLab
  applies these masks. The public query blocks complete selected
  patches. The two full-plane cuts each leave both sides open.
* Of 33 restrictions, 25 keep an interior crossing. Seven separate
  the starts while retaining exterior access on both sides. Only
  the low global ceiling on the symmetric floor removes both exits.
  This is a finite enumeration of the chosen masks. It provides
  no general accuracy estimate or rule for selecting a principal
  finding. The original `POC-1` and `MOU-1` remain unchanged.

On Ixtlilton, `MolI_dev@3.14`, one idle-priority CPU, 3 GiB address
limit. Both strict backends used SciPy/Qhull, shared faces, positive
area for dry adjacency, one worker and zero size filter. Wet and dry
graphs and the recorded measurements agreed. Both dry inventories
are empty. The offline Rust rebuild matched the strip study SHA-256.
The second replay reproduced both result files byte for byte.

| Model | Reference elapsed (s) | Replay elapsed (s) | Replay CPU (s) | Replay peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: |
| Symmetric | 12.07 | 27.16 | 24.88 | 176292 |
| Moved row | 15.08 | 73.97 | 21.89 | 176004 |

Each replay checks the full-hull certificate and both backends.
Shared load and the three-second monitor affect elapsed times.
The reference runs peaked at 168584 KiB. See [documentation checks](documentation_checkpoint.md#competing-routes-2026-12-28).
No change to the production code, feature catalogue or plan counts.

### 28 December 2026 access and interior

**Completed the second comparison under [#178](../pending_proposals/dfnd_anchored_escape.md#access-and-interior-on-28-december-2026).**
The [matched wells](../../docs/content/benchlab/synthetic/matched_well_collar/anchor_ownership.md)
test four fixed positions at eight radii in each geometry. The
prediction (`c5a040ce`) separates loss of the upper midpoint from
loss of the upper region. In the collared well at 1.40625 Å the
midpoint is excluded. A point 0.15625 Å lower still fits, and
9.03% of the upper void selected at 1.328125 Å survives. The old
display ID now refers to its sibling. The two surviving regions
together retain 0.5888% of the pocket at 0.9375 Å. The uniform
well reverses which point fits at 1.484375 Å. Match descendants
by inclusion on a fixed model and state the volume denominator.

Rechecked the original 97 atoms and finite topology at all 16 cuts.
For each well, five volume references were reused after matching
the source, certificate and positions. Three additional cuts
(`e4afb2ee`) include both mouth thresholds and the displaced-point
test. The public replay (`2ac3bf6d`) agrees with the independent
assignments and earlier profiles, graph records and volume balances.
Strict Python and Rust agree on all 64 positions, parent and opening
assignments, wet and dry graphs and descendant balances.

The [three shelf controls](../../docs/content/benchlab/synthetic/surface_shelf_to_core/entrance.md)
at two probes reproduce the predictions (`c9abbbb4`) and the original
topology and face-policy result keys (`ffff6b05`). A path at 3.75 Å
bypasses the low restriction. Blocking the entire free portal
separates the sides. Each retains the same opening, including above
the filled site. The old core position in that control is excluded.
Only the attached shelf has verified approaches within 0.5 Å of the
wall to the declared entrance. Keep this distinction when testing
whether an approach controls access to an interior.

The shelf checks allow a witness on the boundary of a closed
half-space. Verified vertical routes lie strictly on opposite
sides. Compare all graph keys across backends within each policy.
Across `face` and `positive_area`, validate the component and link
keys in their own result first, then compare the other wet fields,
dry cells and public measurements. No shelf case has full-dimensional
dry cells. The two dry rules have no adjacency to distinguish here.

| Input | Additional volume references (s) | Paired replay (s) | Peak replay RSS (KiB) |
| --- | ---: | ---: | ---: |
| Uniform well | 63.30 | 159.69 | 225748 |
| Collared well | 60.34 | 147.59 | 219088 |
| Attached shelf | — | 15.09 | 180160 |
| Detached shelf | — | 18.09 | 180984 |
| Filled site | — | 15.08 | 180452 |

Elapsed times include the independent topology check and both
strict backends over every radius per replay. Shelf times include
both dry policies and up to three seconds of monitoring overhead.
New well references peaked at 169656 KiB. On Ixtlilton, used
`MolI_dev@3.14`, SciPy/Qhull, shared faces, positive-area dry
adjacency for the wells, one worker and no size filter. Rebuilt
the strict library in isolation with the same SHA-256 as the strip
study below. See [documentation checks](documentation_checkpoint.md#access-and-interior-2026-12-28).
Public behavior and delivery counts are unchanged.

### 28 December 2026 whole and local shapes

The maintainer reviewed the four outcomes below. The agreed
[direction and study order](wet_morphology_hierarchy.md) for
[delivery 2](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
allow a `Groove` or `Cleft` to describe a whole finding or a
localized part. One wet component may also support peer findings.
The distinction between a principal pocket and a lateral recess
remains a hypothesis to test. Preserve competing interpretations.

**First comparison completed under [#178](../pending_proposals/dfnd_anchored_escape.md#strip-coverage-on-28-december-2026).**
The [protocol](../../docs/content/benchlab/synthetic/wet_morphology_controls/strip_coverage_protocol.md)
was fixed at `22fb55c8`. The [results](../../docs/content/benchlab/synthetic/wet_morphology_controls/strip_coverage.md)
separate a clear rectangular core, other free space in the same
span and two ends. At 1.4 Å both extended long spans account for
98.4% of center volume to the displayed precision. Their cores
account for 91.6% and 87.8%. The well reaches 92.1% in span yet
has no preferred horizontal axis. Both probes keep the wide groove
and narrow cleft candidates local, leaving the well unresolved.
Each extended span misses free volume and aperture at both ends.
These development controls supply no dominance threshold.

Each of the six SciPy/Qhull inputs has one strict wet component,
one aperture and the original `POC-1` and `MOU-1` within its capture.
Python and Rust agree on result and graph keys, dry counts, end
assignments and measured intervals. Blocking both original sections
separates three parts, each incident on the same original aperture.
Independent lattice bounds (`26557567`) cover the comparison of the
public totals and the three volumes (`c35bbbe0`). The finite validator
(`99d6c991`) checks the unsplit topology on an equivalent trimmed
domain, including 24 positions across the six inputs. Only the
lattice reference measures the extended fractions.

| Geometry | Full sites | Validator sites | Dry cells per cut | Paired replay (s) | Topology (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Wide | 590 | 183 | 1905 | 253.03 | 126.60 |
| Narrow | 678 | 145 | 2456 | 150.73 | 75.42 |
| Compact | 450 | 57 | 1681 | 69.32 | 33.35 |

These are single-worker verification costs on Ixtlilton in
`MolI_dev@3.14`. Each paired replay includes both radii and both
backends with measurements and checks. Topology covers both radii.
The narrow topology run was interrupted and repeated successfully.
Peak RSS across successful replays was 275,244 KiB and across the
topology checks 173,684 KiB. The shared lattice reference took
21.11 s and 187,116 KiB. Built the strict clipping library offline
from the locked sources with one release codegen unit and
`extension-module`, SHA-256
`5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`.
The [documentation check](documentation_checkpoint.md#strip-coverage-2026-12-28)
records test and build scope. Public behavior and delivery counts
are unchanged.

### 27 December 2026 four controls for local shape and access

Delivery 2 of the [static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
has reached the [four-control review](../../docs/content/benchlab/synthetic/wet_morphology_controls/fold_and_roof_escape.md#what-do-the-four-controls-tell-us)
under [#178](../pending_proposals/dfnd_anchored_escape.md). The
stepped floor and transition below share a trapping profile despite
different shape evidence. The two further controls resolve whether
partial obstruction implies trapping.

* **Folded corner.** At 1.58 Å the line admits two disjoint
  intervals. A checked internal detour connects them in the same
  Pocket. A normal exit attains the fit bound everywhere on that
  line. The transverse width remains unresolved.
* **Partial roof.** At 1.40 Å every straight exit from the displaced
  station is blocked. A bent path attains its fit bound. Two other
  positions share a Pocket at 1.44 Å and occupy different Voids at
  1.52 Å. A full independent enumeration with 252 atoms at 1.52 Å
  recovers those two closed regions, one open region and its only
  mouth. The displaced station alone cannot establish shape extent.

**Review scope.** The [28 December decision](#28-december-2026-whole-and-local-shapes)
sets the next test before exposing a shape reader or assigning local names.
The proposed record keeps the measured extent, the original parent,
the probe radius and each position's own fit, paths and reachable
mouths. Keep mixed and unresolved results. A common trapping profile
cannot select a shape. Retain the held-out family review, dry and
mixed controls and the [synthetic coverage review](wet_feature_delivery.md#coverage-matrix)
before new protein studies and third-party comparisons. No changes to
runtime behavior, the public API or completed delivery counts.

**Reproduction.** [Protocol](../../docs/content/benchlab/synthetic/wet_morphology_controls/fold_and_roof_protocol.md)
`5d7e2556`, [independent bounds](../../devtools/benchlab/fold_roof_reference.py)
`5bbf499a` and [paired replay](../../devtools/benchlab/fold_roof_replay.py)
`7aacb924`. SciPy/Qhull, shared faces, positive-area dry adjacency,
minimum size zero, one worker in `MolI_dev@3.14`. Ten pairs matched
on result, wet and dry keys, dry cell counts, public families, routes
and 42 readings per backend. The strict Rust clipper was built offline
from the locked recipe in private scratch. Its SHA-256 was
`5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`.

The extra voids prompted [a separate protocol](../../docs/content/benchlab/synthetic/wet_morphology_controls/roof_voids_protocol.md)
`9b06921d` before inspecting their support. The first follow-up run
incorrectly expected the point below the opening to remain free.
The floor excludes it above 1.47410 Å. [Follow-up](../../devtools/benchlab/roof_voids.py)
`27940c83` keeps that point and uses its original hull projection to
identify the mouth. Independent verification matched all three parents
and the mouth. The other nine cuts have geometric controls at the
declared supports. They do not carry that full-inventory guarantee.

| Serial check including its own verification | Wall seconds | Peak RSS in KiB |
| --- | ---: | ---: |
| Continuous bounds and position predictions | 7.68 | 168,976 |
| Ten pairs of strict captures with public reads | 60.21 | 237,800 |
| Two roof cuts with independent topology at 1.52 Å | 156.58 | 202,780 |

The focused nine-file panel passed 40 tests. Ruff and formatting
passed across the checkout, as did the Topography and seven-file
type checks. See the [offline site check](documentation_checkpoint.md#folded-corner-and-partial-roof-2026-12-27).
Full-suite, remote CI and deployment evidence remain separate.

### 27 December 2026 local shape and escape on two open cuts

Delivery 2 of the [static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
is active under [#178](../pending_proposals/dfnd_anchored_escape.md).
The [stepped floor and transition](../../docs/content/benchlab/synthetic/wet_morphology_controls/shape_and_escape.md)
start as one Pocket with one Mouth each. On the step an inclined
exit survives vertical blockage on the shallow line. Farther
along, the deep line and the unresolved transition share a
trapping profile. At 4.55 Å all four midpoints reach four
mouths on the step and eight on the transition. At 4.58 Å each
has a different void. At 4.625 Å the line has lost fit while
seven and eight whole-system voids remain. The public catalogue,
API, DFND policies and plan counters above are unchanged.

The [four-control review](#27-december-2026-four-controls-for-local-shape-and-access)
adds the folded and partly covered cases at their saved positions.

**Evidence and replay.** Predictions `169d3557` and `ae0e1795`,
[continuous bounds](../../devtools/benchlab/shape_escape_reference.py)
`1d6c3726`, full-inventory follow-up `6c4410ce` after observing
seven voids on the step. The [strict replay](../../devtools/benchlab/shape_escape_replay.py)
`5a8ee3e3` uses all atoms, one SciPy/Qhull mesh per system, strict
shared faces, positive-area dry adjacency and zero minimum size.
On Ixtlilton in `MolI_dev@3.14` the locked offline Rust companion
had SHA-256 `5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`.
The 28 Python and Rust captures agreed on recorded wet and dry
signatures, public families and anchored measurements. The
[independent check](../../devtools/benchlab/shape_escape_topology.py)
`f810cc47` matched all 14 finite region and mouth assignments
using the covered-slab proof and checked power cells. It verifies
the center topology. The separate backend check covers the dry graph.

| Serial run including its checks | Stepped floor | Transition |
| --- | ---: | ---: |
| Both strict backends, seven radii each | 78.26 s, 275,372 KiB | 72.22 s, 272,712 KiB |
| Independent topology and mouth comparison | 66.19 s, 266,368 KiB | 72.22 s, 268,264 KiB |

Times are wall time and memory is peak RSS with one idle-priority
CPU and a 3 GiB address limit. The directed panel passed 48 tests
plus the [figure check](../../tests/test_shape_escape_replay.py).
Repository Ruff, format, bounded Topography mypy, focused typing
and [the site check](documentation_checkpoint.md#shape-and-escape-2026-12-27)
passed. Full-suite, installation and remote CI qualification remain
separate.

**Coordination.** The [latest #198 trial](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-19193)
offers `bounds.bundle` at `12e5e6a3` on top of the optional power
rows experiment. Keep it separate from the planar sign and anchor
reuse trials. This study uses the reference configuration.

### 27 December 2026 area changes towards a channel outlet

Delivery 1 of the [static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
now has a [two-scale arm comparison](../../docs/content/benchlab/synthetic/chamber_with_four_windows/arm_area.md)
under [#179](https://git.uibcdf.org/MolI/topomt/issues/179).
The [section query](physical_section_partition.md) in `d040496f`
accepts `include_portal_area=True`. Keep the step and direction
with each difference. A local minimum at 12.5 Å occurs on both
arms. At 15 Å the next window contracts on one arm and reopens
on the other. Both retain the four public Chamber extents and
15.47178 Å³ of disputed volume. Preserve this ambiguity under
[#38](https://git.uibcdf.org/MolI/topomt/issues/38). The catalogue,
default detection and the two plan counters above are unchanged.

The [local shape comparison](#27-december-2026-local-shape-and-escape-on-two-open-cuts)
continues with delivery 2. Revisit nonaxial child admission only with
independent support for choosing among the measured boundaries.

**Verification.** Protocol `9e7c0585`, independent area reference
`8fcfac60`, [paired replay](../../devtools/benchlab/arm_area_readback.py)
`85c73bbe`, [worked example](documentation_checkpoint.md#areas-on-a-selected-section-2026-12-27)
`9d6450b8`. In `MolI_dev@3.14` on Ixtlilton, use SciPy/Qhull and
the locked offline Rust companion identified in the serial study
below. The 128 public section queries and four Chamber evaluations
took 108.34 s together, with 203,184 KiB peak RSS on one idle-priority
CPU and a 3 GiB address limit. This includes reference checks and
graph comparisons. The section, arm, aperture and axial panel passed
91 tests. The executed reader, DFND book, registration and Chamber
evaluation panel passed 29 and the figure check passed separately.
Repository Ruff and format checks, bounded Topography mypy and
focused typing checks passed. Full-suite, installed distribution and
remote CI checks remain separate.

**Coordination.** The [new #198 report](https://git.uibcdf.org/MolI/topomt/issues/198#issuecomment-18790)
offers an optional `--power-rows` recipe against `05884718`. Keep
the reference pin unchanged. Review the candidate separately from
the planar sign experiment and the [#201 reuse changes](https://git.uibcdf.org/MolI/topomt/issues/201#issuecomment-17910).
The submitted performance measurements belong to their authors.

### 27 December 2026 registered rooms, walls and occupancy

Deliveries 1 and 3 of the [static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
now reach a full [registered axial sequence](registered_axial_chambers.md#registering-the-complete-chain)
under [#38](https://git.uibcdf.org/MolI/topomt/issues/38). The
[protocol](../../docs/content/benchlab/synthetic/two_chamber_tube/serial_registration_protocol.md)
was fixed in `08fb67ad` and the independent per-atom reference in
`a4d81915`. The implementation is `76c661cf`. The [worked example](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain.md#which-atoms-line-the-two-interior-chambers)
and [reader](../../docs/content/user/reading_topography.md#register-every-room-in-a-chain)
are in `ae11f54b`. No new catalog system or change in default detection.

Use `register_axial_chamber_chain` for a certified sequence, or keep
the read-only query below. Controls now span two, three and four
chambers. On the five-ring Channel the middle two rooms share atoms
8–11 and portal 1. Each has a second portal and no original Mouth.
Adding twelve buried sites preserves the independent per-site area
checks. A ball centered at portal 1 occupies the two middle chambers
equally. Keep the denominator of this pose measurement separate from
the chamber volume for the probe center.

The [subsequent comparison](#27-december-2026-area-changes-towards-a-channel-outlet)
tested the direction of area change on the staggered arms and
retained all four extents.

**Verification.** Ixtlilton, `MolI_dev@3.14`, one idle-priority CPU,
one numerical thread and a 3 GiB address limit. SciPy/Qhull provided
the mesh. The isolated Rust clipping companion built offline from
the locked source had SHA-256
`5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`.
With both backends available, the serial reference, geometry,
registration, pair and chain panel passed 52 tests (215,876 KiB peak
RSS). The wall, pose, rectangular and pair panel passed 70 (312,476
KiB). After hardening the terminal side check, the reader, DFND book,
staggered alternatives and registration panel passed 57 (427,280 KiB).
These selections overlap. A trusted pair and pose evaluator saved
before the code change preserved their IDs and occupancy on reload.
Repository Ruff and format, bounded Topography mypy, the focused
13-file type check, both indexes and 17 report checks passed. See the
[documentation checks](documentation_checkpoint.md#registered-serial-chambers-2026-12-27).
The full suite, installed distribution and remote CI remain separate.
Removed the task's isolated checkout, compiler outputs, temporary site
and test caches. Verified that its scratch directory was gone.

**Other work received on Forgejo**

- [#201](https://git.uibcdf.org/MolI/topomt/issues/201#issuecomment-17910)
  has separate reuse and hull changes in
  `/fast_data_2/MolI/topomt/local_data/benchlab/truxy-anchor-reuse-2026-12-27/`.
  Both patch digests matched `SHA256SUMS`. Patch 01 applied in an
  isolated clone of `ae11f54b`. Patch 02 requires 01 and passed the
  applicability check in that order. Review 01 first. Preserve the
  exact anchor choices and attribution within each provider. The
  submitted timing evidence belongs to `24852ac7`. No switch of mesh
  provider or new protein characterization is needed for this review.
- [#51](../packaging_and_environments.md#published-policy-review-on-27-december-2026)
  passed isolated administrative checks. Reserve owner validation
  for an authorized site turn. [#74](../pending_proposals/track_python_matrix_evidence.md#clean-source-and-generated-versions-on-27-december-2026)
  reproduces different source and installed versions. Preserve the
  tested SHA and use a separate clean checkout for release checks.

### 27 December 2026 four rooms on one Channel

Delivery 1 of the [static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
now includes the [read-only chain](public_axial_capacity.md#ordered-rooms-at-the-captured-probe)
under [#179](https://git.uibcdf.org/MolI/topomt/issues/179). The
[five-ring protocol](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain_protocol.md)
was fixed in `c165a0e3`. The independent checker and sealed intervals
are in `c9ce9bbd`. Public readback, DFND evidence and the
[worked example](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain.md)
are in `d8c54133`. These are controls in the existing tube unit.

The measured chain has four rooms and three interior portals.
Two rooms have no exterior opening. At 1.5625 Å two different
portals close together and leave a Pocket, a Void and a Pocket.
At 1.6015625 Å a second Void appears. The all-atom reference
confirms the component and exterior incidence changes. At the
1.5234375 Å capture both strict backends recover the room volumes
and areas, with all contributions conserved by original wet region.
Reversing input order with source IDs retained preserves the physical
assignments. A local part ID has no independent registry lifetime.

The [registration delivery](#27-december-2026-registered-rooms-walls-and-occupancy)
above completes the follow-up on two-portal axial rooms.

**Checks.** Ixtlilton, `MolI_dev@3.14`, SciPy/Qhull, one idle-priority
CPU, one numerical thread, 3 GiB address limit. The reference took
7.71 s (144,180 KiB peak RSS). The first paired readback took 18.07 s
(181,324 KiB), using the isolated Rust companion identified in
the checked result. A final paired replay reproduced the new archive
byte for byte and all four earlier extents in each staggered arm on
each backend. See [source guards](../../tests/test_axial_chamber_chain.py).
The chain, axial and section selection passed 53 tests. The
rectangular, staggered, junction and chamber selection passed 39,
including callers that omit area integration. Repository Ruff and
format checks, bounded mypy and the ten-file focused check passed.
See the [reader and web checks](documentation_checkpoint.md#four-rooms-in-series-2026-12-27).
Full-suite, installed-package and remote CI checks remain separate.

### 27 December 2026 three rectangular tubes

The [reserved axial controls](../../docs/content/benchlab/synthetic/two_chamber_tube/rectangular_throats.md)
complete the held-out check for two certified children under
[#179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38). The geometry and
predictions are in `80027204`, the independent reference in `79473919`
and both strict backend checks and the reader example in `060b90a1`.
The [tests](../../tests/test_rectangular_throats.py) cover all 19
geometry and radius combinations, including exact contact.

At a probe radius of 1.5234375 Å, the single throat at 0.625 Å gives
two registered Chambers of 0.894138 and 0.298936 Å³. The two three-room
tubes have tied or unequal throats. Both retain the center on the
Channel with a measured extent, without registering a pair. At a
radius of 1.640625 Å, both exclude the midpoint, yet the unequal
tube retains an enclosed middle room. Follow the component as well
as its witnesses. The public replay of the two staggered arms matched
all four frozen alternatives on each backend.

The [serial measurement](#27-december-2026-four-rooms-on-one-channel)
now covers the follow-up on the parent. The [explicit registration](registered_axial_chambers.md#registering-the-complete-chain)
also admits both three-room controls as complete chains.

**Local evidence.** Ixtlilton, `MolI_dev@3.14`, SciPy/Qhull, one
idle-priority CPU, one numerical thread and 3 GiB address limit.
The independent calculation took 19.25 s (144,172 KiB peak RSS).
The full paired study took 36.16 s (180,048 KiB). The staggered
public replay using frozen reference bounds took 42.14 s (203,148 KiB).
The isolated Rust build used the same recipe and SHA-256 as the
staggered study. The two study files passed 21 tests. The axial,
registry, contact and reader selection passed another 54 tests with
both backends available. Repository Ruff and formatting, bounded mypy
and the three-file type check passed. See the
[HTML verification](documentation_checkpoint.md#rectangular-throats-2026-12-27).
Static delivery 1 remains open beyond the axial pair. The two plan
counters are unchanged. Full-suite, installed-package, remote CI
and publication checks remain separate.

### 27 December 2026 staggered walls and competing chamber extents

The [two-plane transfer](../../docs/content/benchlab/synthetic/chamber_with_four_windows/staggered_window.md)
under [#179](https://git.uibcdf.org/MolI/topomt/issues/179) is complete
for both reserved arms. See the protocol in `902f8e73`, frozen predictions
in `4ed4d626`, checked partitions in `edb83faf` and study in `8349049c`.
Three search offsets on each arm retain a location interval containing
the independent area minimum at 12.5 Å. Each interval excludes both
planes where a sphere on the supplied axis fits most tightly. The
area comparison alone supports continued narrowing in one arm and
excludes it in the other. Keep the position interval in the search
result. The analytic proof uses the symmetry of this particular fixture.

The [guard](../../tests/test_staggered_window.py) checks the area,
the four paths and the assignment of the original outlets. On both
geometries the independent checker, the two strict DFND backends and
the public query agree for four distinct cuts. The reference volume
is 47.94191 Å³ at the construction plane. The three local cuts span
0.31000 Å³ and including the early cut gives 15.47178 Å³ of disputed
space. The registered Channel keeps all four extents. Replaying
the earlier repeated and widened apertures with the revised Python
test helper reproduced the two archived public results exactly.

Keep the probe, path, direction, section size, search intervals and
neighboring area bounds together for review as an arm descriptor.
The [held-out axial study](#27-december-2026-three-rectangular-tubes)
now includes the public replay of these alternatives.

**Local evidence.** On Ixtlilton, `MolI_dev@3.14`, SciPy/Qhull,
one idle-priority CPU and a 3 GiB address limit, predictions took
24.08 s (164,864 KiB peak RSS). The two paired Python and Rust checks
took 180.46 s (207,340 KiB) and 174.44 s (208,436 KiB) respectively
for the contracting and reopening arms. The offline locked release
build of `devtools/benchlab/rust_clipping` with `extension-module`
had SHA-256 `5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`.
All 93 targeted tests, Ruff, formatting, bounded Topography mypy
and the three-file type check passed. See the
[local HTML check](documentation_checkpoint.md#staggered-walls-2026-12-27).
Both plan counters are unchanged. Full-suite, installed, remote CI
and publication checks remain separate.

### 27 December 2026 locating sections between samples

The [interval study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_localization.md)
resolves the half-step sampling control on all six supplied arms
under [#179](https://git.uibcdf.org/MolI/topomt/issues/179).
The protocol is in `dd86aebd`, localization and frozen positions in
`34cf7420`, replay in `0f895170` and the study page in `f4b37578`.
All 52 positions and area bounds agree at offsets of zero, one half
and one third of a step. The two shifted grids miss every exact
position in their initial samples. Each search interval has one
certified minimum here. The proof does not establish that the
interval contains only one local constriction on arbitrary inputs.

The [guard](../../tests/test_window_localization.py) checks the
156 contact witnesses, coverage, analytic controls and replay of the
two selections and four abstentions. The replay uses the measured
volume contrast at identical positions on the same inputs. The
[checked partitions](#27-december-2026-nested-chamber-boundaries)
and competing public extents remain unchanged.

The [staggered wall study](#27-december-2026-staggered-walls-and-competing-chamber-extents)
extends the interval check to a pair of noncoplanar geometries.

**Local evidence.** On Ixtlilton, `MolI_dev@3.14`, one idle-priority
CPU and a 3 GiB address limit, the location pass took 48.18 s wall
time with 164,824 KiB peak RSS. A fresh generation reproduced the
archive byte for byte. All 85 targeted tests passed, including the
public chamber queries. Ruff, formatting, the bounded Topography
mypy project and the three-file check passed. See the
[local HTML check](documentation_checkpoint.md#interval-localization-2026-12-27).
Static delivery 1 remains open. Both plan counters are unchanged.
Full-suite, installed, remote CI and publication checks remain separate.

### 27 December 2026 nested chamber boundaries

Static delivery 1 under [#179](https://git.uibcdf.org/MolI/topomt/issues/179)
and [#38](https://git.uibcdf.org/MolI/topomt/issues/38) remains open.
The [contraction study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_transition.md)
uses the protocol in `d05c1ce5`, the predictions in `de13451e` and the
checked partitions in `14158ee6`. Three consecutive sampled constrictions
of decreasing area recover the 10 Å window in the earlier single arm.
The repeated windows still tie. On the reserved pair the rule selects
12.5 Å when the arm narrows and abstains when it reopens. Both cases
have the same construction chamber. Both cuts connect the same four
mouths and differ by 15.38131 Å³. Preserve `multiple_extents` on
`CHA-1`. The public catalogue, DFND and both plan counters are unchanged.

The [interval check](#27-december-2026-locating-sections-between-samples)
above addresses the sampling offset discovered in this comparison.

**Local evidence.** Ixtlilton, `MolI_dev@3.14`, SciPy/Qhull and one
idle-priority CPU with a 3 GiB address limit. The Rust companion came
from `devtools/benchlab/rust_clipping` with `cargo build --release --locked
--offline -j 1 --features extension-module` and one codegen unit. The
library SHA-256 was `5035024c2eed7b8c93896ba0d371f59abe9c0024dc0a240841c1a17e95e05b67`.
The two Python and Rust checks took 138.45 and 294.19 s wall time
with peak RSS 212,116 and 213,232 KiB. CPU time was about 115 s each.
The second run included deliberate pauses under shared load. Use the
[BenchLab commands](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_transition.md#reproduce-the-experiment)
to repeat the experiment. The two former paired-aperture public
results reproduced their archived values with the generalized helper.
The window, section and partition checks passed 55 tests and the
public chamber suite passed seven. Ruff formatting and lint, bounded
Topography mypy and the three-file type check passed. See the
[local HTML check](documentation_checkpoint.md#chamber-window-transfer-2026-12-27).
Full suite, installed replay, remote CI and publication remain separate.

### 27 December 2026 public pose reach

Static delivery 5 under [#39](https://git.uibcdf.org/MolI/topomt/issues/39)
now includes `Topography.evaluate_pose_reach`. See [the acceptance
record](pose_reach_mixed.md#public-reach-query) and [reader example](../../docs/content/user/reading_topography.md#which-pocket-reaches-each-part-of-a-pose).
Commit `752bd0ff` shares the assignment proofs with BenchLab. Commit
`c3fecd88` supplies package geometry, a typed reader and the public
examples. Existing G3 occupancy, parent classification and the two
plan counters above are unchanged. This increment does not close the
wider static or molecular acceptance criteria.

The [nested chamber review](#27-december-2026-nested-chamber-boundaries)
above resumes delivery 1 after this pose study.

**Local evidence.** Ixtlilton, `MolI_dev@3.14`, SciPy/Qhull, one
idle-priority CPU and one numerical thread per library, 3 GiB address
limit. The three commands below passed in order (80 tests in 280.60 s,
35 in 253.95 s, 34 in 134.35 s). Peak RSS was 351,712, 312,472 and
422,284 KiB respectively. Ruff and formatting passed, as did the
bounded Topography mypy project and the focused 13-file check.
The [documentation checkpoint](documentation_checkpoint.md#probe-reach-on-an-aligned-pose-2026-12-27)
records the local HTML build. Full-suite, packaging, remote CI and
release qualification remain separate under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

```bash
python -B -m pytest --receptor=llm tests/test_pose_reach.py tests/test_feature_pose.py \
  tests/test_feature_pose_evaluator.py tests/test_chamber_pose.py \
  tests/test_feature_wall_areas.py tests/test_swept_volume.py
python -B -m pytest --receptor=llm devtools/tests/test_pose_reach.py \
  devtools/tests/test_pose_prism.py devtools/tests/test_pose_mixed.py
python -B -m pytest --receptor=llm tests/test_reading_topography.py tests/test_dfnd_documentation.py
```

### 26 December 2026 simultaneous partial reach on aligned poses

`b656c5e1` advances static delivery 5 under
[#39](https://git.uibcdf.org/MolI/topomt/issues/39). The
[joint intersection bounds](pose_reach_mixed.md#direct-bounds-on-joint-reach)
are optional in BenchLab. They keep the original directional-only
negative control. The registered wet features, the public G3 occupancy
calculation and the stage counts above are unchanged.

* The intermediate prism at `43/512` nm has all eight classes. Of
  the single sphere, 21.56960% is reached by all three pockets and
  18.68282% by none. The [complementary reference](pose_reach_mixed.md#complementary-calculation)
  computes misses independently of DFND cloud construction and shares
  the bounded face integral. Projecting to two owners, clipping to half
  the pose and tightening the budget all retain their expected meanings.
* [Five and seventeen overlapping balls](pose_reach_mixed.md#results)
  meet the original precision at zero target cuts. The compact chain
  required more joint calculations than the long one. Keep the upper
  limit of three partial owners per piece for this experiment.
* `a5de8069` · A [bent pose with unequal radii](pose_reach_mixed.md#result-of-the-transfer)
  separates exterior, clash, reached and unreached portions. A local
  four-source test retains accurate marginals while leaving the joint
  distribution unresolved.

The [public delivery decision](pose_reach_mixed.md#delivery-decision)
was implemented on 27 December. See the current sequence above.

**Checks.** Ixtlilton in `MolI_dev@3.14`, one idle-priority CPU,
one numerical thread per library and 3 GiB address limit. At the first
revision, 9 mixed controls passed in 129.62 s (195,712 KiB peak)
and 35 previous controls in 117.95 s (310,176 KiB peak). The two
additional tests (`-k 'bent or four_partial'`) passed separately in
22.88 s (192,684 KiB peak). Ruff, formatting, the bounded Topography
mypy project and four changed Python files passed. Full-suite, package,
remote CI and release checks remain separate under
[#81](https://git.uibcdf.org/MolI/topomt/issues/81).

```bash
python -B -m pytest --receptor=llm devtools/tests/test_pose_mixed.py
python -B -m pytest --receptor=llm devtools/tests/test_pose_reach.py \
  devtools/tests/test_pose_prism.py devtools/tests/test_fixed_pose_space.py
```

### 26 December 2026 public route composition and mixed residues

Under [#151](https://git.uibcdf.org/MolI/topomt/issues/151) the static
delivery 5 now includes an optional reader for limiting length. This
does not change the completed stage counts or open a protein study.

* `bc8bc6f0` · [Four leucines](route_chemistry.md#a-mixed-residue-on-an-authored-channel).
  The two halves of an authored channel have 75% and 25% matched
  limiting length despite identical residue scores and a 50% matched
  wall. Losing one group name and withholding two atom labels can
  have the same coverage while losing different atoms.
* `38ae5740` · [Cost by radius count](route_chemistry.md#cost-of-several-radius-classes).
  A strict midpoint loser needs a valid equality against the winner
  to matter inside the interval. The screen retained all ordered
  events in the timed panel. Times refer to the sweep alone.
* `c0faadc9` · [Public route reader](route_chemistry.md#reading-a-traversal).
  Save the ordered profile once and reuse labels or captured sites.
  Preserve the original clearance when two events cannot be separated.
  Keep group polarity in BenchLab until the model and assignment
  contract are ready for public use.

The [joint pose study](#26-december-2026-simultaneous-partial-reach-on-aligned-poses)
above records the next handoff.

**Checks.** Ixtlilton, `MolI_dev@3.14`, one idle-priority CPU, one
numerical thread per library and a 3 GiB address limit. The commands
below passed 108 tests in 47.58 s (363,372 KiB peak) and 34 tests in
175.34 s (422,572 KiB peak). Ruff, formatting, the bounded Topography
mypy project and nine targeted files passed. See the [HTML check](documentation_checkpoint.md#limiting-atoms-on-a-supplied-path-2026-12-26).
Full suite, package, remote CI and release validation remain separate
under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

```bash
python -B -m pytest --receptor=llm tests/test_route_profile.py \
  devtools/tests/test_route_chemistry.py devtools/tests/test_route_sites.py \
  devtools/tests/test_residue_route.py devtools/tests/test_mapped_wall_polarity.py \
  tests/test_wall_profile.py tests/test_wall_chemistry.py \
  tests/test_feature_route_clearance.py tests/test_feature_route_access.py \
  tests/test_scientific_attribution.py
python -B -m pytest --receptor=llm tests/test_reading_topography.py tests/test_dfnd_documentation.py
```

### 26 December 2026 paired access and simultaneous partial reach

Under the [static handoff](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
these are delivery 5 controls. The stage counts above are unchanged.

* `e0514006` · [#204 paired access](../pending_proposals/paired_site_access.md).
  The existing public `shared_faces` and `get_probe_access_profile`
  operations recover direct partner occlusion, persistent receptor
  closure and a remote control. The example keeps the two-sided cleft,
  unresolved matches and parent edges of the branched series. Carry
  its procedure to 3PGF after specifying the mapped site in the
  molecular phase. No protein result has been inferred.
* `33a021ea` and `f17e300b` · [#39 three partial pockets](pose_reach_prism.md#measurements).
  The new directional test is optional in BenchLab. All eight owner
  classes meet the frozen budget at the upper and lower positions,
  including a clash at the lower position. The intermediate pose needs
  the [additional joint proof](pose_reach_mixed.md#results).
  [Small batches](pose_reach_prism.md#batch-memory-on-ixtlilton)
  of up to eight poses matched separate results exactly.

The [public route review](#26-december-2026-public-route-composition-and-mixed-residues)
above records the next decisions and handoff.

**Verification.** On Ixtlilton in `MolI_dev@3.14` with a 3 GiB address
limit, a single idle-priority CPU and one numerical thread per library,
the two selections below passed 44 tests in 35.23 s (409,504 KiB peak)
and 63 tests in 142.82 s (314,336 KiB peak). The first reported the
NumPy shape deprecation in `test_dfnd_input_context.py`. The second
preceded one formatting-only change to the intermediate pose test.

```bash
python -B -m pytest --receptor=llm devtools/tests/test_paired_access.py \
  tests/test_probe_access_profile.py tests/test_dfnd_input_context.py
python -B -m pytest --receptor=llm devtools/tests/test_pose_prism.py \
  devtools/tests/test_pose_reach.py devtools/tests/test_fixed_pose_space.py \
  tests/test_swept_volume.py tests/test_feature_pose.py
```

Both offline indexes, 17 reporting and comparative tests, repository
Ruff lint and formatting, project mypy and targeted `--check-untyped-defs`
on the five changed Python files passed. Public code and documentation
are unchanged. Full suite, installed wheel, site, notebooks and release
checks remain separate under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

### 26 December 2026 limiting atoms, local walls and route chemistry

The [current static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
has new synthetic evidence for deliveries 3 and 5 under
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#151](https://git.uibcdf.org/MolI/topomt/issues/151).
The developer queries remain in BenchLab. Public API, classification,
graph construction, default costs and earlier progress counts are unchanged.

* `223581fc` · [Matched arms](route_chemistry.md#what-changes-when-the-right-gate-closes).
  The direct profiles preserve seven equal minima. Closing the return
  adds atom 97 to one tie. Marker 80 belongs to both walls but only
  limits traversals taking the side arm. The blind detour is blocked.
  Resampling preserves the accepted profiles and all missing shares.
* `3da13883` · [Within-group chemical contrast](route_chemistry.md#different-atoms-of-the-same-group).
  Each propan-1-ol group presents two different carbons. The same 50%
  whole-wall match fraction accompanies local shares of 100/0, 75/25
  or 0/100 percent on opposite halves. The original MolSysMT
  reference-state assignment survives with its chemical graph key.
* `4466f1c0` and `ec6c524d` · [Unequal radii](route_chemistry.md#unequal-atom-radii).
  The central ring of the two-chamber tube limits 64.7524% of the
  prescribed axial length. On [two short intervals](route_chemistry.md#disjoint-limiting-atoms-and-local-wall-atoms)
  **none** of the four limiting atoms has positive area on the local
  wall of the probe at 0.215 nm. Keep these supports separate in future
  readers. A limiting atom by itself does not establish physical contact.

The [paired access and pose checkpoint](#26-december-2026-paired-access-and-simultaneous-partial-reach)
records the subsequent controls and open decisions.

**Verification on `ec6c524d` source.** Ixtlilton, `MolI_dev@3.14`, one
idle-priority CPU, one thread per numerical library and a 3 GiB address
limit. The following selection passed **103 tests** in 38.77 s with
peak RSS 370,008 KiB. The final control ran before committing its tested
source. The new experiments use SciPy/Qhull and Python DFND.

```bash
python -B -m pytest --receptor=llm \
  devtools/tests/test_route_chemistry.py devtools/tests/test_route_sites.py \
  tests/test_feature_route_clearance.py tests/test_feature_route_access.py \
  tests/test_side_arm_study.py tests/test_wall_chemistry.py tests/test_wall_profile.py \
  devtools/tests/test_mapped_wall_polarity.py tests/test_scientific_attribution.py
```

The 17 reporting and comparative checks, both offline indexes,
repository Ruff lint and formatting, project mypy and targeted
`--check-untyped-defs` on the two new modules and their tests passed.
Full suite, installed wheel, site, notebooks and release checks remain
separate under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

### 26 December 2026 molecular order, group assignments and joint pose reach

Use the [five-delivery route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
for the static handoff. This work advances deliveries 3 and 5. The
six-stage geometric panel above has its own denominator. The wider
route, synthetic review and eventual protein comparison remain open.

* `3059c7ca` · [#37](https://git.uibcdf.org/MolI/topomt/issues/37).
  [Molecular order](../topography_input_context.md#molecular-atom-order)
  fixes the mismatch between requested and extracted source atoms
  with `hydrogen_policy='include'`. A mixed-element cube checks that
  a permutation of selection indices gives the same mesh and public
  atom support. Original selection and source-axis order remain
  separately available. The MolSysMT extraction contract suffices.
* `c40f7458` · [#151](https://git.uibcdf.org/MolI/topomt/issues/151).
  [Ordered group annotations](feature_wall_areas.md#ordered-group-annotations)
  recover 75% known by all three weights, preserve repeated names and
  distinguish a known zero, a missing label and an undefined mean.
  The developer reader checks changed group membership, labels,
  geometry and state, and preserves attribution on historical reads.
* `8f72af51` · [#39](https://git.uibcdf.org/MolI/topomt/issues/39).
  The [asymmetric controls](pose_reach_study.md#asymmetric-gates-and-the-triangular-prism)
  recover partial reach of overlapping balls and a single shared
  volume from three pockets. After one cut, the shifted pose still
  has a 1.91% joint uncertainty budget. Two cuts meet the target.
  [Four poses](pose_reach_study.md#four-poses-on-the-same-source)
  agree exactly with separate calls at 1.643 versus 2.417 s median
  CPU time. These are synthetic BenchLab measurements.

The [route and group follow-up](route_chemistry.md) above covers
the two arms and the within-group control. The three partial owners
remain the next pose measurement.

**Verification on `8f72af51` source.** Ixtlilton, `MolI_dev@3.14`,
one idle-priority CPU, one thread per numerical library, 3 GiB address
limit, SciPy/Qhull. Run `python -B -m pytest --receptor=llm` with
each selection below. The first two selections ran before committing
their tested code. No environment or installed package changed.

* **151 passed** in 43.44 s, peak RSS 489,548 KiB. Two existing NumPy
  deprecations from the shape-mutation test. Use
  `tests/test_dfnd_input_context.py tests/test_dfnd_input_policy.py tests/test_dfnd_geometry_snapshot.py tests/test_topography_input_binding.py tests/test_topography_input_context.py tests/test_dfnd_documentation.py devtools/tests/test_mapped_wall_polarity.py devtools/tests/test_chamber_polarity.py tests/test_wall_profile.py tests/test_wall_chemistry.py tests/test_scientific_attribution.py`.
* **58 passed** in 115.86 s, peak RSS 312,528 KiB. Use
  `devtools/tests/test_pose_reach.py devtools/tests/test_fixed_pose_space.py tests/test_swept_volume.py tests/test_feature_pose.py`.
* **17 passed** on `tests/test_reporting_protocol.py tests/test_comparative_findings.py`.
  Report and comparison indexes, Ruff lint and formatting, project
  mypy and eight focused files passed. The extended
  `--check-untyped-defs` check on `topomt/dfnd/graph.py` and
  `tests/test_dfnd_input_context.py` still reports 27 diagnostics.
  Against `2bf8e0e8` with `--shadow-file` the messages agree exactly
  after stripping line numbers. These include missing SciPy stubs,
  inferred container types and optional contexts.
* The [offline HTML check](documentation_checkpoint.md#molecular-input-order-2026-12-26)
  passed. Full suite, installed wheel, notebook execution and
  release validation remain separate under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

### 26 December 2026 partial reach of a pose by two pockets

At `03265f8c` the [developer experiment](pose_reach_study.md#results)
under [#39](https://git.uibcdf.org/MolI/topomt/issues/39) recovers the
four-ball partition and the independent cap volumes for two partial
controls. A single spatial cut resolves competing claims on the
middle ball. The 1 Å sphere next to the tube wall remains fully
reached in the buried mesh. Use [the reproduction record](pose_reach_study.md#reproduction-and-cost)
for the 55 directed passes and the per-case costs. Keep this separate
from the public resident measure. No scientific discrepancy was found
on this panel. The wider static route remains open.

### 26 December 2026 fixed space and reach by multiple pockets

The [study](fixed_space_pose_study.md) uses the controls in `98a69b92`
to test a spatial measure for [#39](https://git.uibcdf.org/MolI/topomt/issues/39).
In the tube a fully reached sphere overlaps 0.664184 Å³ of dry cells
after adding buried sites. At 1.4 Å each midplane ball splits 50/50
by space. Both pockets can reach one ball and neither can reach
the other. The 52 directed tests passed.
The public G3 measure, feature registration and DFND rules are unchanged.
Full-suite, release and molecular validation remain separate.

### 26 December 2026 chamber occupancy, repeated poses and group polarity

This extends [delivery 5 of the static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins).
The wider route remains open. SciPy/Qhull stays the reference, with
the same wet and dry rules, promotion policy and original measurements.

* At `796d6432` the [user example](../../docs/content/user/reading_topography.md#how-does-a-pose-divide-between-chambers)
  follows a 1 Å sphere through two registered chambers. Both the empty
  and the occupied volumes add across the cut. The [buried-site control](resident_pose_evaluation.md#what-the-tube-measures)
  accounts for the 66.50 Å³ difference between fixed-box and resident
  volumes in the dry cells. Shared carriers in `separated_gates` can be
  declined while keeping contacts. [Four poses on the same channel](resident_pose_evaluation.md#repeated-poses)
  took 3.050 s directly and 1.524 s including one preparation.
* At `e61a95d6` the [group scale study](feature_wall_areas.md#polarity-of-the-groups-facing-a-chamber)
  shows two changes of order on synthetic ring labels, one from the
  model and another from the weight. The wall profiles retain the
  original values on the buried mesh. This is a developer experiment.
  There is no default polarity or new public chemical classification.

The [next experiment and active sequence](#where-to-resume-implementation)
now cover ordered maps, asymmetric gates and overlapping poses.

**Local verification.** Ixtlilton, `MolI_dev@3.14`, serial low-priority
CPU, one numerical thread and 3 GiB address-space limit. Temporary
build, caches and test outputs used private task scratch. No shared
environment or provider installation changed.

* **244 distinct source passes and one existing skip.** The graph,
  input, DFND data, API, registry, attribution and developer protocol
  checks passed 143. `nonresident_passage` still lacks an end-to-end
  fixture. Center volumes, sections, profiles, chamber contacts and
  wall areas passed 58. All six archived wall checks and the saved
  14-provider replay passed separately. The last 46 passes included
  31 pose and reader checks, five scale controls and ten previously
  counted profile and chamber checks. Peak observed RSS was 505,040 KiB.
* **60 installed passes** on `796d6432` covering wall chemistry, patches,
  direct and prepared pose queries, chamber volume, the capacity reader
  and DFND documentation. Elapsed 96.30 s, peak RSS 376,140 KiB.
  The [offline build](documentation_checkpoint.md#chamber-occupancy-and-prepared-poses-2026-12-26)
  also used this installation. Later changes affect study tools, checks
  and developer records only. Ruff lint and formatting, project mypy
  and 12 focused files with `--check-untyped-defs` passed. Full CI,
  Python matrix and release qualification remain separate under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

### 26 December 2026 chemistry, connected patches and aligned poses

The [static route](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins)
has new synthetic evidence for delivery 5. SciPy/Qhull remains the
reference. No family, promotion, relation or default has changed.

* `65712ade` binds [hydrophobic matches](feature_wall_areas.md#reference-state-chemistry)
  to the original full chemical graph and selected geometry under
  [#151](https://git.uibcdf.org/MolI/topomt/issues/151). An exchange of
  chemical neighbors changes which two atoms match at the same 50%.
  The [patch reader](feature_wall_areas.md#connected-wall-patches)
  distinguishes one continuous surface from two at the same 5.44 Å².
* `04efd3e1` adds [contacts and resident occupancy](resident_pose_evaluation.md)
  under [#39](https://git.uibcdf.org/MolI/topomt/issues/39).
  The [tube example](../../docs/content/user/reading_topography.md#what-does-a-separate-pose-occupy)
  fills 4.19 Å³ of 372.49 Å³. The channel and left chamber give four
  pairs, the right chamber none. At this revision only the channel
  had volume evidence. Two gate pockets can share resident tetrahedra.

The [next study](#26-december-2026-chamber-occupancy-repeated-poses-and-group-polarity)
tested clipped occupancy, refusal on shared carriers, reference reuse
and a separate group model for polarity.

**Cost on the original tube.** Use the installed wheel, `MolI_dev@3.14`
and one low-priority CPU on Ixtlilton. Capture and register as in the
[wall profile replay](#26-december-2026-wall-composition-on-registered-features).
Prepare the example pose quantities once. Run the following operations
in row order for four rounds, timing public calls with `perf_counter`
after registration. Check the atom and pair identities and the fraction
on every round. Peak RSS for the process was 172,196 KiB.

| Operation | Four elapsed times in ms | Median in ms |
| --- | --- | ---: |
| Left chamber patches, atoms 4 and 5 | 20.73, 14.83, 15.84, 16.03 | 15.94 |
| Left chamber patches, all sites | 51.74, 49.64, 50.62, 55.70 | 51.18 |
| Channel pose with `include_occupancy=False` | 244.03, 238.43, 246.58, 258.66 | 245.31 |
| Channel pose including occupancy | 804.36, 787.38, 844.72, 827.06 | 815.71 |

Each direct call measured the reference wall again. These timings
cover a 12-atom fixture. They do not estimate protein throughput.

**Verification.** Offline copy of `04efd3e1`. The two-pass `pip wheel`
command rejected inconsistent version strings after versioningit rewrote
the [tracked version file](../packaging_and_environments.md). Recreated
that file from HEAD in scratch and called `setuptools.build_meta.build_wheel`
once with the build interpreter in `topomt-dev`. Installed
`0.5.0+1184.g04efd3e1` into a disposable target without dependency changes.
Wheel SHA-256 `30f820373ca6c33f6d2c3dce739ae4e63a78602fe99c7753e3f3db2f4340f1f9`.
All 16 changed runtime files matched their source bytes and loaded from
the target. The [documentation checks](documentation_checkpoint.md#wall-patches-and-pose-evaluations-2026-12-26)
used this installation.

* **47 installed passes** across `test_wall_chemistry`,
  `test_feature_wall_patches`, `test_feature_pose`, `test_dfnd_documentation`
  and the chamber capacity reader. Wall time 25.03 s, peak 374,488 KiB.
* **207 source regression passes, one skip.** An initial combined run
  reached its 95 CPU-second cap. Three separate serial runs completed.
  The first covered DFND graph and data, Topography input, registry
  queries, API, attribution, reporting and comparison checks (143).
  The existing `nonresident_passage` end-to-end example still lacks a
  fixture. The second covered center volumes, section partitions, wall
  profiles, chamber contacts and wall areas (58). The six archived wall
  comparisons ran separately (6). No partial-run counts are included.
* Ruff lint and formatting, the project mypy profile and nine focused
  modules with `--check-untyped-defs` passed. Full CI, the Python matrix
  and release packaging remain separate under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

### 26 December 2026 wall composition on registered features

`fbaea611` delivers a [reusable wall profile](feature_wall_areas.md#composition-on-the-measured-wall)
under [Forgejo #151](https://git.uibcdf.org/MolI/topomt/issues/151).
The [reader](../../docs/content/user/reading_topography.md#what-fraction-of-the-wall-do-these-atoms-present)
starts from a feature ID. The [two chambers](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md#which-chamber-presents-more-of-the-middle-ring)
show how totals and proportions can rank the two walls differently.
The [four-carbon control](../../docs/content/dfnd/measurements.md#same-geometry-different-chemical-neighbors)
checks the first separate MolSysMT assignment. TopoMT accepts supplied
categorical labels. It does not infer general chemical character.

The [following implementation](#26-december-2026-chemistry-connected-patches-and-aligned-poses)
adds the first state-bound assignment, connected surface control and
independent pose measurements.

**Cost of reuse.** On Ixtlilton with one low-priority CPU and
`MolI_dev@3.14`, capture the original tube at 0.215 nm with
`devtools.benchlab.bounded_feature_ownership._capture`, register both
axial chambers with the Python backend and select the first. Start the
clock after registration. Four calls to `get_feature_wall_profile`
took 188.34, 182.89, 181.76 and 186.26 ms. Mark 4–7 as the middle ring
and the remaining eight source atoms as ends. Alternate complete labels
and missing atom 4. Twenty calls to `composition` on the fourth profile
took 3.38–3.94 ms each, median 3.73 ms. Counts, coverage and fraction
bounds matched the fresh queries. The timing process, including the
chemical control, peaked at 233,944 KiB RSS. This measures reuse on
eight lining atoms. Detection time and scaling to proteins remain separate.

**Verification.** Built the wheel in a disposable local checkout with
versioningit 2.3.0 and installed it into a temporary directory. SHA-256
`59cae9982708e92d2b1e76d5e0a997a267e6f40af6d6365b172ba4ba70d651eb`.
All three changed runtime modules matched the source bytes and loaded
from the isolated installation. With SciPy/Qhull, Python clipping and
one worker, **82 directed tests passed** in 34.20 s wall time with
384,716 KiB peak RSS. The panel included the new profile, chamber
atom contacts, the regular solid angle, the public registry queries,
input context, the chamber reader, DFND examples, prior chemistry
helpers, attribution, reporting and comparative checks.

Ruff and the project mypy profile passed. The two new modules also
passed `--check-untyped-defs`. Applying that extra flag to the entire
`Topography.py` produced the same four optional-index diagnostics in
`_add_to_indexes` and `_remove_from_indexes` as baseline `5710bf79`.
See the [documentation checks](documentation_checkpoint.md#wall-composition-2026-12-26).
Full CI and the support matrix remain with [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

### 26 December 2026 atomic walls of registered chambers

Under [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180), follow the
[chamber ID](../../docs/content/user/reading_topography.md#which-atoms-line-each-chamber)
to its supporting atoms, positive-area wall atoms and limiting contacts.
The [method and admission checks](registered_axial_chambers.md#atom-roles-on-both-sides-of-the-throat)
restrict the new measurements to registered axial chambers.

| Check | Verified scope |
| --- | --- |
| Establish each side independently | The [BenchLab replay](../../docs/content/benchlab/synthetic/two_chamber_tube/chamber_atom_roles.md) checks six chambers at 2.15 Å. The separate box certificates, limiting contact dimensions and triangle-flux bounds agree with both public surfaces per atom and in total. |
| Separate support from lining | Adding four buried sites changes the supporting atoms and splits a wet region across the cut. Each chamber retains 24.54371 Å² on the probe-center wall and 7.76834 Å² on the atoms. |
| Reject an equal split | Moving the middle ring by 0.3125 Å gives 28.38733 and 21.17222 Å² on the probe-center wall. The cut adds no wall area. |
| Preserve identity and uncertainty | [Reader tests](../../tests/test_chamber_atom_contacts.py) cover graph preservation, area balance by region, source reordering, saved readback, units, attribution and rejection of a changed capture, probe or cut. |

On Ixtlilton, the [replay](../../devtools/benchlab/chamber_atom_roles.py)
reproduced the receipt byte for byte in 12.27 s with 170 MiB peak RSS.
Its SHA-256 is `cfd7ca9634967dadc059c3d6dba92580501149a4314cfd178075571f0e1b83bf`.

**Verification of `5069f0e8`.** The 130 distinct directed tests below
passed on Ixtlilton in `MolI_dev@3.14` using one CPU per run. SciPy/Qhull
supplied the mesh. The chamber and parent panels exercised both Python
and Rust graph construction. Wall measurements ran in Python.

| Selection | Installation | Passed | Wall time | Peak RSS |
| --- | --- | ---: | ---: | ---: |
| Chamber atom roles, registration, axial capacity, section partition and the corresponding reader example | Wheel | 30 | 62.8 s | 208 MiB |
| Parent contacts and walls | Wheel | 46 | 75.4 s | 312 MiB |
| Frozen parent wall controls at six probe settings | Wheel | 6 | 71.0 s | 337 MiB |
| Remaining reader examples except the long tube, DFND documentation, reporting and comparative finding checks | Source | 47 | 21.7 s | 344 MiB |
| Previously deferred long tube reader from end to end | Wheel | 1 | 113.1 s | 368 MiB |

The isolated build used `137e65ff` plus the change, with versioningit 2.3.0
for the build step. The seven changed runtime modules matched the source
bytes. TopoMT wheel SHA-256
`c31c462df8eb632ce362a1be7462682ebdb31470ddc80754ceb3b5cbc0e6ce86`.
Rust clipping wheel SHA-256
`443ef3fe1ffd859ba64970c89a5cc51db0dd82b94fccf3548070194acf74d265`.

Ruff, scoped mypy and both offline indexes passed. The strict Sphinx build
used the documentation tools in `topomt-dev` with the candidate wheel and
notebook execution off. The site verifier checked 611 pages and 299,418
local links. The rendered download matched the frozen receipt. The full
suite remains deferred to the [CI checkpoint](https://git.uibcdf.org/MolI/topomt/issues/81).

**Follow-up delivered above.** The supplied-label check now covers
a missing label, a buried support atom and a shared atom with unequal
contributions.
The [provider review](../provider_observations.md#which-surface-is-polar)
gives reproducible values for the supplied-label control on both chambers
and separates counts, wall area and contact area.

### 25 December 2026 local wet-wall relation

| Check | Verified scope |
| --- | --- |
| Establish local reach independently | The [five-site control](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#register-a-local-wet-wall-contact) has a triangular shore of $1/8$ nm². The independent power-cell bounds agree on reached, threshold and gap cases. |
| Certify a positive-area patch | An exact disk fits inside both the convex shore polygon and one probe placement. The result retains the past-beach witness in the neighboring dry carrier. |
| Keep wet and dry incidence separate | Two wet parents can use the same polygon and dry bank while retaining separate local regions. A six-site control establishes whole-feature reach from a distant carrier and excludes a local registration on the same polygon. |
| Register and read through a feature ID | `reaches_shore` retains original atom IDs, geometry, probe and dry component key. Copy, rename, replacement and saved readback preserve the registered scope. |
| Publish the checks | The reader example and the four-case BenchLab receipt reproduce the selected evidence. The JSON receipt identifies the numerical model and query independently of its transient occurrence ID. |

On Ixtlilton, 75 directed tests passed in 84.8 s wall time with
about 343 MiB peak RSS on one CPU. The larger selection hit the 85
CPU-second budget. Twenty-five reader tests passed in 35.5 s with the
long tube reader deferred. Ruff, scoped mypy, the offline indexes, a scoped
MyST build and byte-for-byte receipt replay passed. Full-suite and full-site
checks stay under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

The [26 December study](#26-december-2026-atomic-walls-of-registered-chambers)
follows this step with the independently checked wall of a delimited wet
subregion. The separate question of contact through a specified shore disk
remains open.

### 25 December 2026 directional candidate links and individual projected holes

| Check | Verified scope |
| --- | --- |
| Follow several measured caps | The [paired-roof study](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#follow-several-relief-candidates-across-views) matches both $1/12$ nm³ caps across positive `z` and `x`. Steepening the left face leaves one match and a $1/3$ nm³ cap measured only in the `z` view. |
| Preserve competing links and unavailable support | `compare_candidates` keeps positive intersections and their connected groups on one captured query. The supplied subset control retains both links to a common group. The wet-carrier control distinguishes unqualified candidates from measured candidates without a link. |
| Recover oriented projected boundaries | `get_footprint_boundaries` traces exact exposed segments with the filled area on the left. The point-contact fixture revisits its contact vertex and still has zero holes. |
| Locate holes and islands | The [two-hole fixture](../../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_topology.md#recover-individual-boundaries-and-islands) recovers holes of $11/128$ and $3/32$ nm². Its island lies in the first hole. An oblique control verifies exact squared hole area. |
| Preserve public readback and scope | The public examples exercise the candidate report and boundary geometry. Their records preserve optional scientific attribution. The topology and boundary receipts describe the projected plane independently of probe access and wet-wall relations. |

On Ixtlilton, 102 directed tests passed in 32.6 s wall time with
about 428 MiB peak RSS. Twenty-four reader tests passed in 16.1 s.
The previously deferred long tube reader was outside this run.
Ruff, scoped mypy, both offline indexes and the isolated MyST
build passed. The two new receipts and the earlier footprint
topology receipt reproduced byte for byte. Full-suite and
full-site checks stay under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Continue under [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) with a controlled
local wet-wall relation. Establish its participating wet support,
wall patch and dry incidence on independent synthetic geometry
before exposing a registration. Add any cross-direction aggregation
of reliefs only after qualifying a rule for competing links.

### 25 December 2026 relief extent comparison and projected topology

| Check | Verified scope |
| --- | --- |
| Compare two views of the same relief | The [tilted cap](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#compare-qualified-extents-in-three-dimensions) is qualified along positive `x` and `z`. Both views recover the same tip and share the analytic $4/3$ nm³ cap. |
| Quantify agreement across meshes | `compare_extent` intersects the exact saved pieces in their stored coordinates and retains both captured supports, the common volume and the one-sided differences. |
| Separate remeshing from movement | The resampled roof shares $2/3$ nm³ with zero difference. The lateral displacement preserves both original volumes and leaves $68/3267$ nm³ of symmetric difference. The raised cap contains the original and adds $1/12$ nm³. |
| Measure planar connectivity | The [topology controls](../../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_topology.md) distinguish two disjoint strips, a segment connection and a single point contact. The point-contact union has one closed component and two segment-connected components. |
| Measure holes and preserve readback | The ring has area $3/4$ nm² and one bounded hole. The projected topology survives saved readback and gap rejection. Both scientific reports retain optional attribution and public reader examples. |

On Ixtlilton, 93 directed tests passed in 29.5 s wall time with
about 428 MiB peak RSS. Twenty-two reader tests passed in 19.7 s.
The previously deferred long tube reader was outside this run.
Ruff, scoped mypy, both offline indexes, the isolated MyST build,
and byte-for-byte replay of both new receipts and the previous
directional sensitivity receipt passed. Full-suite and full-site
checks stay under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Continue under [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) with comparisons
that track several competing reliefs across directions, and a
study of projected boundaries that identifies individual holes.
Keep these planar descriptors and any local wet-wall relations
on their respective measured supports.

### 25 December 2026 relief sensitivity and explicit interface unions

| Check | Verified scope |
| --- | --- |
| Change the viewing direction | The [square-pyramid control](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md#change-the-viewing-direction-and-nearby-samples) recovers a $2/3$ nm³ cap from positive $z$. Positive $x$ places the apex on the projected outline and finds no candidate in the same mesh and query. |
| Compare nearby samples | Adding a coplanar atom changes the source group and increases the carrier count from six to nine while preserving volume and section. Moving the tip laterally shifts the exact section by $1/32$ nm at the same volume. Raising the tip by $1/16$ nm gives $3/4$ nm³. |
| Preserve a supplied footprint gap | The [explicit union](../../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_gap.md#register-the-union-of-the-supplied-subfootprints) registers $1/4$ nm² over two disjoint parts. The convex realization still measures $1/2$ nm² under the same association. |
| Qualify shared area and rejection states | The overlapping pair contributes $1/8$ nm² of shared area once, recovering a union of $1/2$ nm². Exact squared area survives an oblique projection. Gap and wet-carrier controls retain their geometry without admitting support. |
| Recover the typed realization | Reordered subfootprint selections keep the same interface ID. Membership stays scoped to the captured participants, and saved readback, rename and removal preserve each realization's geometry. Both BenchLab receipts are reproducible. |

On Ixtlilton, 83 directed tests passed in 29.9 s wall time with
about 428 MiB peak RSS. Twenty reader tests passed in 15.6 s.
The previously deferred long tube reader was outside this run.
Ruff, scoped mypy, both offline indexes, the isolated MyST build
and byte-for-byte replays of the new sensitivity and union
receipts passed. Full-suite and full-site checks stay under
[#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Continue under [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) with direction
comparisons of the same relief and a quantitative boundary comparison
across resampled meshes. For interfaces, study the connectivity and
holes of supplied projected unions before assigning topology to the
polygon decomposition. Local wet-wall relations retain their own
evidence and qualification.

### 25 December 2026 directional dry candidates and a footprint gap control

| Check | Verified scope |
| --- | --- |
| Define directional dry-relief candidates | `discover_dry_reliefs` identifies upward hull seeds against a certified retained rim and groups them by exposed mesh triangles. The flat control has no candidates and a planar retained reference yields an unsupported assessment. |
| Recover separated relief | The [separated roof](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/directional_relief.md) yields two disjoint $1/6$ nm³ caps. Asking for both as one group yields `disconnected`. |
| Preserve competing supports | The folded pair recovers the common $5/6$ nm³ support, $1/54$ nm³ overlap of the extremal hypotheses and $14/27$ nm³ unassigned. The coplanar middle site preserves the group while the two extremes leave $2/3$ nm³ unassigned. |
| Expose qualified and unresolved groups | The [public search](../../docs/content/user/reading_topography.md#discover-dry-relief-candidates) preserves source IDs, capture and probe context. A wet cap remains visible as a candidate. Registration stays explicit, and measured group intersections can be reported without assigning the contested volume. |
| Qualify the convex footprint limit | The [interface gap control](../../docs/content/benchlab/synthetic/local_polygonal_interface/footprint_gap.md) measures $1/2$ nm² for one convex envelope and $1/4$ nm² for the union of the two supplied disjoint footprints. The middle gap accounts for the difference. |

On Ixtlilton, 18 directed tests passed in 8.9 s wall time with
about 295 MiB peak RSS, and four reader tests passed. Ruff, scoped
mypy, both offline indexes, the isolated MyST build and replay of
both new receipts byte for byte passed. Shared CPU pressure
limited this delivery to the focused checks on one low-priority
worker. Expanded suite and full-site checks stay under
[#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Continue under [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) with controls for
how the relief boundary changes with the viewing direction and
nearby samples. Qualify an explicit union of participant subfootprints
against the measured gap before offering a nonconvex realization.
Keep automatic registration and local wet-wall relations tied to
their own evidence.

### 25 December 2026 local polygonal interfaces and typed realizations

| Check | Verified scope |
| --- | --- |
| Measure convex planar footprints | The [two-triangle reference](../../docs/content/benchlab/synthetic/local_polygonal_interface/index.md) yields an exact overlap of $9/128$ nm². A center on an existing hull edge preserves the footprint. Nonplanar and lower-dimensional participant selections abstain. |
| Qualify dry support locally | Five independently covered carriers support the patch on a capture with a wet region elsewhere. A spectator participates in some carriers while the registered feature retains only the two declared molecular participants. The smaller probe yields a certified free witness and `wet_carrier`. |
| Recover both incidences at a shared face | The intermediate-face control supplies one area owner and one opposite dry contact. With the smaller probe, both carrier IDs appear in the rejection evidence. |
| Expose a typed realization | The `realizes` relation links the registered feature to its captured declaration and shares the admitted patch. Reads by feature or association follow rename, copy, replacement, removal and trusted restore. |
| Deliver a reproducible study | BenchLab records exact source hashes, covering atoms, free witnesses and carrier IDs. The [public example](../../docs/content/user/reading_topography.md#register-a-local-polygonal-interface) executes the local registration and relation readback. |

On Ixtlilton, 64 directed tests passed in 35.8 s wall time, with
about 427 MiB peak RSS. Eighteen reader tests passed in 19.5 s.
The previously deferred long tube reader was outside this run.
Ruff, scoped mypy, both offline indexes, the isolated MyST build
and byte-for-byte reproduction of the polygonal receipt passed.
Full-suite and full-site qualification stay under
[#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Continue under [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) with a bounded
candidate rule for dry-relief discovery and independent controls
for competing supports. For broader interface realizations, add
controls for footprint gaps before assigning a nonconvex
support, and keep wet-wall and projected-interface relations distinct.

### 25 December 2026 registered oblique interfaces and local dry relief

| Check | Verified scope |
| --- | --- |
| Admit a supplied normal | The public interface evaluator and registry accept parallel rectangles along a Cartesian axis or an explicit normal. The [oblique control](../../docs/content/benchlab/synthetic/planar_interface_patch/oblique_support.md) recovers an area of $\sqrt{2}/8$ nm² on the same six original dry carriers. |
| Close the gap and boundary controls | The exact squared gap separates positive, gap-excluded, line, point, empty and unsupported assessments. The $(3,4,0)$ control checks the inclusive limit and the immediately smaller representable limit. |
| Preserve capture and registry semantics | Sign and scale changes reuse the patch ID. Trusted readback preserves the exact squared measures and restores the earlier Cartesian record layout. |
| Localize the dry relief | In the [local dry control](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/local_dry_relief.md), six original carriers recover a $2/3$ nm³ cap in one dry bank beside wet cells. A smaller radius opens an independently certified point inside the cap and yields `wet_carrier`. The wet features remain present. |
| Deliver public and synthetic evidence | The [reader examples](../../docs/content/user/reading_topography.md#register-a-projected-interface) exercise registration and saved records. BenchLab retains the analytic controls and their original mesh and query keys. |

On Ixtlilton, 60 directed tests passed in 31.5 s wall time with
about 427 MiB peak RSS. Seventeen reader tests passed. The long
tube reader was excluded from this bounded replay after reaching
the CPU limit in the previous delivery. Ruff, scoped mypy,
both offline indexes, the isolated MyST build and byte-for-byte
replays of both BenchLab receipts passed. Full-suite and full-site
qualification stay under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Continue under [#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) with controlled
nonrectangular participant footprints and typed relations. Qualify a
local patch with additional spectator atoms before broadening the public
interface scope. Automatic relief discovery still needs a candidate
definition and independent controls for competing supports.

### 24 December 2026 registered dry relief and oblique support trial

| Check | Verified scope |
| --- | --- |
| Certify the whole dry relief | The [assessment](relief_and_interface_admission.md#dry-relief-evidence) certifies the retained center hull, then accounts for the connected $5/6$ nm³ relief in the original dry carriers. A flat group has zero relief. |
| Keep competing subset hypotheses | The pair leaves $1/54$ nm³ of overlap and $14/27$ nm³ unassigned. The coplanar control has zero overlap and leaves $2/3$ nm³ unassigned. Both assessments retain the whole group and withhold a unique assignment. |
| Store the measured feature | The [public reader](../../docs/content/user/reading_topography.md#register-a-dry-relief) registers a `Protrusion` and reads its three-dimensional support and measurement by ID. |
| Verify the captured evidence | Source reordering preserves extent, and trusted legacy restore, rename and copy preserve the intended registry behavior. The saved assessment carries SciPy/Qhull and native component-analysis credit. |
| Qualify a supplied oblique realization | The [independent area](../../docs/content/benchlab/synthetic/planar_interface_patch/oblique_support.md) is $\sqrt{2}/8$ nm². Six disjoint dry sections cover it. Saved readback under a picometre policy preserves the result and the foreign frame is rejected. |

On Ixtlilton, 51 directed tests passed in 24.5 s wall time with about
427 MiB peak RSS. Sixteen reader tests passed in 16.0 s. The long
tube reader reached the 120 CPU-second cap in the complete reader
run and was deselected for the bounded rerun. Ruff, scoped mypy,
both offline indexes, the isolated Sphinx render and byte-for-byte
oblique receipt replay passed. Full-suite and full-site qualification
stay under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Next, qualify the public oblique contract with a normal and gap,
including zero-area and unsupported cases. Extend dry relief to a
local dry scope bounded independently of neighboring wet regions
before proposing automatic discovery. Keep the unresolved split
and broader typed relations under #37 and #38.

### 24 December 2026 bounded projected interface admission

| Check | Verified scope |
| --- | --- |
| Keep the dry alternatives | The [admission replay](relief_and_interface_admission.md) binds the $5/6$ nm³ group and its unresolved individual hypotheses to one captured mesh and query. Save and readback preserve the overlap and unassigned volumes. |
| Declare molecular endpoints | `declare_interface` resolves two disjoint selections from the captured MolSysMT frame and keeps an immutable declaration independent of the feature registry. |
| Evaluate the patch | `evaluate_projected_interface` checks a two-rectangle dry capture and separates a positive projection from edge, empty and excessive-gap outcomes. The $1/8$ nm² result survives axis permutations. |
| Register the qualified realization | `register_projected_interface` gives the positive-area projection an `Interface` ID and a two-dimensional captured spatial support. The [public example](../../docs/content/user/reading_topography.md#register-a-projected-interface) measures the original dry pieces. |
| Verify capture and lifecycle | Negative assessment preserves the declaration. Rename, copy, replacement, removal and trusted restore preserve the intended ownership of evidence. A different capture receives an independent association. Completed measurements carry optional attribution. |

The directed suite passed 102 tests and two reader checks. A final
13-test admission replay also passed, including an older pickle
without the interface registry fields. The earlier dry competition
receipt reproduced byte for byte. Ruff, scoped mypy, both offline
indexes and the isolated Sphinx render passed. Full-suite and
full-site verification remain under
[#81](https://git.uibcdf.org/MolI/topomt/issues/81).

Continue with a reusable dry-group support definition and validate
whether to expose whole-group relief by feature ID. Broaden interface
review to a supplied oblique patch only after proving its support and
recording its relation to dry carriers and participant selections.

### 24 December 2026 competing dry extents and analytic interface patch

| Check | Verified scope |
| --- | --- |
| Measure competing relief | The [competing dry supports](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/competing_relief.md) reproduce two individual $1/6$ nm³ extents and an overlap of $1/54$ nm³ on the same $5/6$ nm³ dry cap. The individual hypothesis volumes survive reversal. |
| Test a unique assignment | Adding a coplanar site preserves the joint extent and eliminates positive-volume overlap between the two tested hypotheses. Their uncovered remainder remains $2/3$ nm³, so the trial still withholds a unique individual assignment. |
| Measure the facing patch | The [planar patch panel](../../docs/content/benchlab/synthetic/planar_interface_patch/index.md) recovers the independent $1/4$ and $1/8$ nm² projected areas from disjoint slices of the actual DFND dry carriers. |
| Preserve the alternative criteria | The area and molecular pair criteria disagree in both directions on the offset faces. Edge, point, empty projection and a gap beyond the threshold have distinct support records. |
| Check declaration and capture scope | A declaration with two resolved chains survives a negative measurement and saved readback. Foreign frames and source occurrences, and altered participant endpoints, are rejected. |

Both receipts reproduced byte for byte. Single-worker replays on
Ixtlilton took about 3.5 s at 166 MiB peak RSS for competing relief
and 4 s at 282 MiB for the planar patch. The directed suite passed
90 tests. Ruff, scoped mypy, both indexes and the isolated Sphinx
build with the downloads passed. Full-suite and full-site
validation remain under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

These controls supply the independent evidence for the bounded
admission delivery above.

### 24 December 2026 grouped dry relief and contact-only evidence

| Check | Verified scope |
| --- | --- |
| Recover grouped relief | The [multisite study](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/multisite_relief.md) recovers a connected group on a folded base. A coplanar site remains part of the group even though removing that site alone preserves the hull. The unraised control yields no relief. |
| Verify local extent | Independent hull volumes and the analytic fold integral agree with exactly clipped dry carriers at $5/6$ nm³. The source roles and physical extent survive reversal and readback. |
| Establish a contact-only reference | Three [contact-only frames](../../docs/content/benchlab/synthetic/contact_only_interface/index.md) have one dry bank and no free component or opening. The nearest-corner bound independently certifies complete exclusion. |
| Compare association evidence | The named inclusive threshold yields four pairs below it, four at equality and zero above. It also yields two pairs in the fused-bank pocket. The restricted participant has no qualifying pairs and no local wall evidence. |
| Verify capture boundaries | Pair evidence survives save and pm readback, rejects foreign captures and frames, and survives a probe change on the same occurrence. The wet wall evidence has its own result support. |

The new receipts and the prior one-site folded receipt replayed
byte for byte. The single-worker checks on Ixtlilton took 3.1 s
and 167 MiB peak RSS for grouped relief and 4.1 s and 282 MiB for
contact evidence. The directed suite passed 87 tests. Ruff, scoped
mypy, both indexes and the isolated Sphinx build with the downloads
passed. Full-suite and full-site validation remain under
[#81](https://git.uibcdf.org/MolI/topomt/issues/81).

The next delivery above covers competing dry hypotheses, a
participant-facing patch with analytic area and a declaration
with its own captured endpoint check.

### 24 December 2026 folded relief and fused-bank participants

| Check | Verified scope |
| --- | --- |
| Infer a nonflat reference | The [folded cap trial](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/folded_reference.md) recovers both supporting planes in the supplied direction. The plain folded reference gives no protrusion candidate. |
| Delimit the dry extent | Eight dry carriers support the cap in each raised control. Both tips are 0.5 nm high. Exact carrier clipping and independent hull volumes agree on $2/3$ and $1/2$ nm³. The off-ridge result preserves its physical extent under reversal and readback. |
| Resolve molecular participants | The [fused-bank control](../../docs/content/benchlab/synthetic/fused_bank_participants/index.md) uses a PDB with two participant chains and excludes a decoy before DFND. Both chains contribute physical wall to the same pocket and have atoms in its single dry bank. |
| Localize the wall contributions | Chain B's upper atom contributes to the whole pocket and falls outside the chosen box. Selecting only that atom as the second participant yields insufficient local wall evidence. |
| Qualify captured endpoints | Recompute after save and rename in the pm policy. A mouth, another occurrence and another probe each fail the scoped endpoint check. The captured pocket and mouth retain their original references. |

Both receipts reproduced byte for byte. Single-worker replays on
Ixtlilton took 3.2 s and 167 MiB peak RSS for relief and 6.1 s and
278 MiB for the participant control. The directed suite passed
84 tests. Ruff, scoped mypy, both offline indexes and the isolated
Sphinx build with the downloads passed. Full-suite and full-site
validation remain under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

The following delivery extends these measured supports to grouped
relief and a separate contact-only criterion.

### 24 December 2026 bounded ownership and dry relief

Five checks extend the [static route](../topography_implementation_route.md).

| Check | Verified scope |
| --- | --- |
| Wet ownership | The [six-atom boxes](../../docs/content/benchlab/synthetic/separated_gates/local_atom_ownership.md) recover two pieces on shared carriers, then remove terminal wall contributions on the narrower box. The smallest box is completely excluded. |
| Contact dimension | Exact power-cell checks retain the opposite tip as an isolated point and the middle belt atom as a curve at equality. Their two neighboring constructions give patch and exclusion. |
| Source and readback | The original pocket and mouth survive save, rename and a fresh measurement in pm. Wrong-parent and equal-result independent captures reject the evidence. A reversed input preserves the source-indexed walls. |
| Dry relief | The [raised cube and its unraised control](../../docs/content/benchlab/synthetic/dry_cap_and_buried_core/index.md) match exact positive-area dry adjacency and a $2/3$ nm³ exposed cap above the supplied reference plane. The interior tetrahedron has no hull faces. |
| Mixed support | Explicit labels yield one or two participant contributions on individual boxes while the dry bank count is zero. The shared atom in overlapping selections remains attributed to both. The wall union is counted once. |

The wet and dry receipts reproduced byte for byte on Ixtlilton.
With one idle-priority CPU and one worker, the wet replay took about
6 s at 277 MiB RSS and the dry replay about 3 s at 166 MiB. The prior
stepped-floor and covered-roof receipts also replayed byte for byte.
The directed suite passed 79 tests. Scoped typing, the repository Ruff
checks, both offline indexes and the isolated Sphinx render passed.
The full suite and full documentation build remain under
[#81](https://git.uibcdf.org/MolI/topomt/issues/81).

These results cover specific synthetic supports under
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38). The follow-up
adds the nonflat relief and captured molecular controls above.

### 24 December 2026 local atom roles

The [local atom roles study](../../docs/content/benchlab/synthetic/wet_morphology_controls/local_atom_roles.md)
binds two explicit probe-center boxes to the previous shape receipt
at 1.4 Å under [#37](https://git.uibcdf.org/MolI/topomt/issues/37).
Exact power partitions and mesh intersections cover both boxes.
The stepped span retains 33 physical wall contributors and the
covered station retains six, including two added roof atoms. Each
has the same contact IDs and dimensions after reversing source
order and supports trusted local readback in pm. The two meshes
change their carrier unions across orders. An analytic tangent
control exercises a contact of zero wall area. These scopes have
one finite wet component and require an explicit box and confirmed
anchor or route on the original parent.

Each receipt reproduced byte for byte. On Ixtlilton with one
idle-priority CPU and one worker, the two-order stepped replay
took 23.7 s and peaked at 315 MiB RSS. The roof replay took 8.1 s
and 217 MiB. The directed suite passed 54 tests. Ruff, scoped mypy,
the offline indexes and the isolated Sphinx render with both
downloads passed. The isolated render used the existing
`topomt-dev` environment for the MyST extension. Full-suite and
full-site validation remain under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

The following delivery adds the bounded two-parent and limiting
contact checks described above.

### 24 December 2026 local shape readback

The [parent shape reader](../../docs/content/benchlab/synthetic/wet_morphology_controls/parent_shape_observations.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
binds the four reserved controls to a captured parent and mouth.
The stepped floor retains two admitted runs and a 0.86 Å
unresolved interval between them. The transitional and corner
controls retain measured support with different reasons for
abstention. The covered station preserves its local dimensions
and the detour to its original opening as separate results.

The experimental reader checks original occurrence, mesh,
probe result and spatial support. Saved companion evidence
replays with the pm unit policy and after renaming the
parent and mouth. An independent occurrence with the same
result key and a different probe on the same source both
fail to bind the original evidence. All of these bindings use
the existing public spatial-support and route-clearance readers.

The one-worker study took 51.5 s and peaked at 354 MiB RSS.
The receipt reproduced byte for byte. The directed suite passed
64 tests with two strict Rust skips. Scoped mypy, Ruff, the
offline indexes and the isolated BenchLab render passed. A wider
reader selection reached the local execution limit and remains
part of the [validation backlog](https://git.uibcdf.org/MolI/topomt/issues/81).

The receipt records opening carriers and route-clearance witnesses
on their own supports. The following delivery uses the stepped
span and covered station for the localized atom-role scope above.

### 24 December 2026 fold and roof continuation

The [folded and covered transfer study](../../docs/content/benchlab/synthetic/wet_morphology_controls/folded_and_covered_transfer.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) checks
every swept subspan against the probe-expanded atoms. The 1.1 Å
corner retains a near-surface course crossing both original
folds and loses both fold chords at the first larger tested inset.
At a depth of about 0.312 Å on the main carrier, 2.860 Å of the
folded course and 2.069 Å of the 1.4 Å oblique course are still
qualified on their original public parents. The pure normal
control retains 1.979 Å at the same depth in the oblique case.
The corner trial leaves two-wall width unresolved.

The covered groove retains its full 21.25 Å course for both
directions of a 0.04375 Å vertical displacement at 1.4 Å. Larger
tested displacements lose the reference station. Removing the
roof restores the upward 0.0875 Å transfer and direct escape;
the corresponding downward transfer still meets the floor.
The covered station keeps a checked detour to the original
`Mouth` wherever its transfer is certified. At the smaller
upward shift, the measured widths at the same location are
0.158 Å under the roof and 0.555 Å without it.

The one-worker replay took 43.4 s and peaked at 221 MiB RSS.
The frozen receipt replayed byte for byte. The directed suite
passed 60 tests with two skips for the unavailable strict Rust
companion. Ruff, scoped mypy, the offline indexes and the isolated
BenchLab render passed. The full suite and site build remain in
the wider [validation backlog](https://git.uibcdf.org/MolI/topomt/issues/81).

The parent shape readback above exercises these measurements
through captured source support and the original parent and
mouth. Public catalogue promotion has its own review.

### 23 December 2026 resumption checks

Resume [#178](https://git.uibcdf.org/MolI/topomt/issues/178) from the
[shape stability](../../docs/content/benchlab/synthetic/wet_morphology_controls/shape_stability.md)
and [local closure](../../docs/content/benchlab/synthetic/wet_morphology_controls/local_shape_and_closure.md)
studies. Their downloads identify the original query, checked paths,
admitted shape spans and exact geometry. The stepped floor and both bent
cuts have a certified transfer from 0.7 to 2.8 Å below the mouth. The
1.3 Å captures have a one-to-one certificate for the 411 shallow and 255
deep interstitial voids. The local closure control also preserves an
exterior path on the open side throughout the certified enclosure of
its neighboring lobe.

Run the focused checks from the repository root in `MolI_dev@3.14`.

```bash
python -B -m pytest --noconftest --receptor=llm -p no:cacheprovider \
  tests/test_wet_shape_stability.py tests/test_local_wet_shape.py
```

At the pause, those tests and the DFND documentation and reporting checks
passed 16 cases. The earlier scientific delivery passed 54 directed tests
with two strict Rust skips. Its timings and documentation render are
recorded below.

The original resumption plan used these controls to qualify transfers.

1. Start with the [corner cavity](../../docs/content/benchlab/synthetic/edge_cavity/folded_frames.md).
   Reuse the proven charts at 1.1 and 1.4 Å. Check the retained course
   and all transitions over the same support. Preserve the original
   result, parent and opening identities.
2. Repeat in the [partly covered groove](../../docs/content/benchlab/synthetic/partly_covered_groove/interior_course.md).
   Use interior witnesses where the roof blocks a direct inset and
   keep the known exit detour in the comparison.
3. Record the continuous portion of each certified transfer, any missing
   coverage and the corresponding depth and width bounds. Check the
   support at nearby radii. Leave a location unresolved if the available
   paths do not establish the same support.

The wet-shape interpretation remains a BenchLab trial. Decide how to
represent mixed and unresolved spans before catalogue promotion.
SciPy/Qhull is the baseline for the next study. The wider validation
backlog is tracked under [#81](https://git.uibcdf.org/MolI/topomt/issues/81).

**Compare shapes on certified continuations of the same support.**
The [stability study](../../docs/content/benchlab/synthetic/wet_morphology_controls/shape_stability.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) tests
probe radii of 1.3, 1.4 and 1.5 Å at a fixed observation depth.
It separately varies the section from 0.7 to 2.8 Å at a fixed
radius. A surviving shape label can move on the measured
support, as the stepped and shallow bent cuts show. Their
earlier routes can both be transferred into the deepest section
with strict clearance over the entire swept ribbon. The deep
bent control also passes the transfer and public clearance query.

The new voids in the bent cuts at 1.3 Å have independently
checked lattice-cell certificates. These components coexist
with the one open depression whose shape the study follows.
The radius and section panel used 221 s in three serial
batches and peaked at 284 MiB RSS. The transfer controls
used 33 s and peaked at 255 MiB. All three batches used one
worker. The directed suite passed 54 tests with two skips
for the unavailable strict Rust companion. Ruff, scoped
mypy, the offline indexes and an isolated render with both
downloads passed. The complete test suite and site build
remain deferred.

Use the same source support, radius and section when comparing
descriptors. In the next tests, extend certified route
continuation to oblique, folded and partly covered cases and
retain unresolved support wherever the continuation cannot
be shown. Review mixed and unresolved representation before
promoting the trial into the public catalogue.

**Keep shape runs and changes in accessibility as separate evidence.**
The [local shape and closure study](../../docs/content/benchlab/synthetic/wet_morphology_controls/local_shape_and_closure.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) reuses
the automatically selected courses. It bounds depth and width
over complete spans on seven controls. This recovers distinct
local shapes in the stepped floor and distinguishes the shallow
and deep bent cuts. The compact and transitional controls
leave the trial unresolved. The two-direction check in the
narrow cut separates the true transverse width from the
longitudinal span between terminal walls.

A new two-shaft lattice independently certifies closure of one
lobe over a radius interval while its neighbor keeps an open
path to the exterior. Public access samples agree with the
geometric proofs. The original `Channel` has an enclosed
`Void` descendant and an open `Pocket` descendant at the
tested larger radii. Retain the radius, source support,
representative course and certainty of each finding.
The one-worker shape and closure replays took 26.5 and 4.4 s,
with 162 and 202 MiB peak RSS, respectively. Both reproduced
their frozen receipts byte for byte. The directed suite passed
50 tests with two skips for the unavailable strict Rust companion.
Ruff, scoped mypy, the offline indexes and the isolated BenchLab
render passed. The full test suite and documentation build
remain deferred.

The follow-up above tests stability across nearby radii and
section depths before public catalogue review.

**Use depth, width and support together when proposing a local shape.**
The [automatic support follow-up](../../docs/content/benchlab/synthetic/wet_morphology_controls/local_support_selection.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) selects
interior section courses in seven planar tests and transfers two
courses into the single-plane and folded corner openings. A clear
route can cover very little of the intended bend at an unsuitable
depth. Pairing over the full course gives a continuous run of
29.4 Å in the narrow and transitional cuts at the longer reach.
The transitional control still lacks a separated depth and width
interval. Use wall extent as evidence of where to study a shape.
The paired runs alone leave the local shape unresolved.

The matched-well replay now certifies a fixed positive-volume box
for a continuous closed interval of probe radii using the hull
closure at the left endpoint and all-atom clearance of the entire
box at the right endpoint. It gives two scopes per well. Public
anchor samples agree with the independent reference including
closure and loss of fit. The folded and oblique course evidence
survives saved readback by result, parent, mouth and atom identity.
The replay took 85.1 s and peaked at 271 MiB RSS with one worker.
Planar paths, paired length bounds and well results reproduced in
the two runs. The directed suite passed 47 tests and skipped the
two checks that need the strict Rust companion. Ruff, scoped mypy,
both offline indexes and the isolated BenchLab render passed.
The full suite and documentation build remain deferred.

The follow-up above adds automatic depth and width on the same
inferred support and a local enclosure proof with an open neighbor.

**Select and qualify the support of a local wet shape.** The
[wet morphology controls](../../docs/content/benchlab/synthetic/wet_morphology_controls/index.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) recover and
certify the deep bend at 1.4 Å across the full ribbon from 0.7 to 14 Å
below the mouth. Five new controls bound depth and width on
construction-defined strips at 1.4 and 1.6 Å. The stepped floor has
both a groove-like and a cleft-like strip within the same open
`Pocket`. The compact and transitional controls exercise abstention.
Matched well replays track the original support through open,
enclosed and excluded outcomes. The deep-route readback preserves
source atom indices, and the buried axial tube preserves two
previously admissible children and their relations. The geometry
panel took 37.1 s and 278 MiB RSS. The route, lineage and readback
took 13.0 s and 269 MiB RSS, each with one worker.
The directed suite passed 46 tests with two skips for the unavailable
strict Rust companion. Ruff, scoped mypy and both offline indexes
passed. The new BenchLab page renders in isolation with both
downloads. The full documentation build and complete test suite
remain to be exercised.

These candidates are scoped to their strips. The follow-up above
extends course selection and enclosure evidence beyond those tests.

**Construct local frames on an oblique or folded mouth.** The
[corner study](../../docs/content/benchlab/synthetic/edge_cavity/folded_frames.md)
qualifies exact chart coordinates and Cartesian distances on one
oblique face at 1.4 Å and on three faces at 1.1 Å. The two small
planes at 1.1 Å contribute about 0.049% of mouth area. They join
the large central patch through two certified free edge intervals
with positive clear area on both sides. The public route check
confirms the original mouth for both interior chords and the path
across all three supports. The charts provide coordinates for local
measurements on a compact cavity.

The [shallow-section follow-up](../../docs/content/benchlab/synthetic/curved_groove/recovered_bends.md#add-interior-sections-in-the-shallow-cut)
checks five exact planes inside the opening. At 0.5 probe radii
inward, the route covers 97.4–100% of each construction leg at
1.4 Å and all three complete legs at 1.6 Å, within one probe radius.
All ten paths stay in the public pocket. Deeper paths diverge in
projection, so preserve depth alongside the section and avoid a
whole-feature interpretation from one path. The two studies
remain tracked under [#178](https://git.uibcdf.org/MolI/topomt/issues/178).
Both replays reproduced their frozen bytes on one worker. The
corner run took 12 s and peaked at 211 MiB RSS. The shallow scan
took 27 s and 257 MiB. The directed suite passed 31 tests, and
Ruff, scoped mypy, the offline indexes and both isolated MyST
renders passed.

**Check whether an inferred route preserves the bend.** The
[course comparison](../../docs/content/benchlab/synthetic/curved_groove/recovered_bends.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) measures
complete projected coverage on each construction leg. At 1.6 Å
in the deep bend the original interior trace covers 99.1% of the
diagonal leg within one probe radius. The longest free shortcuts
reduce this to 24.8%. Limiting trace displacement to half a probe
radius retains 99.0% with nine vertices instead of fifteen. The
shallow traces already deviate before shortcuts. The original
auxiliary graph for the deep cut at 1.4 Å reached 92.0% projected
witness span. The later ribbon uses a course from an interior section.

The aperture route covers the matched bends at both radii on the
two-radius tolerance. The corner cavity retains one public pocket
and mouth at its two cuts. The rectangular-plane observer abstained
on the oblique single-face and the three-face openings. The later
corner study qualifies local charts, which still need a course
selector across folded supports. The serial
replay took 39 s and 253 MiB peak RSS and reproduced the archive
byte for byte. The directed suite passed 28 tests. Ruff, scoped mypy,
the offline indexes and the isolated MyST render passed.

**Recover the hidden course from interior witnesses.** The
[partial-roof follow-up](../../docs/content/benchlab/synthetic/partly_covered_groove/interior_course.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) builds a
visibility graph from strict interior region and patch witnesses.
At 1.2 and 1.4 Å the inferred covered path reaches $x=-11$ Å,
and the mouth frame reaches $x=-0.5$ Å. The path joins the known
covered station, retains 7.50 Å of continuous paired-wall support
in the closed roof band and connects to the original public mouth.
A two-probe-radius witness reach fragments the auxiliary graph.
Three radii cover the sampled projected span at both probes.
The compact well supplies an abstention control. The one-worker
replay took 16 s and 213 MiB peak RSS and reproduced the frozen
observations byte for byte. The directed suite passed 31 tests.
Ruff, scoped mypy, the offline indexes and isolated MyST rendering passed.
Keep this observer scoped to a single planar mouth. Qualifying a
course on more general openings and assessing scale on held-out
wide and narrow shapes remain under #178.

**Bound continuous wall pairing and the volume that survives closure.** The
[follow-up](../../docs/content/benchlab/synthetic/curved_groove/wall_extent.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) measures paired
wall contacts over full height bands along the bent construction course.
At 1.4 Å and a transverse reach of 4.2 Å, the projected paired support
is 14.36–23.38 Å² in the shallow cut and 50.44–76.01 Å² in the deep cut.
A two-sphere control loses its paired length when one sphere is shifted
longitudinally. The shorter reach gives overlapping bounds on the bends.

The deep cut has one open and three enclosed components at 5.85 Å in
the public calculation. At 5.851 Å, independent hull closure and box
volume bounds corroborate enclosure of the remaining 1.25658 Å³. It is
0.02362% of the open volume at 1.4 Å. The independent fraction is bounded
by 0.0150% and 0.0363%. The replay used one worker, took 54 s and peaked
at 279 MiB RSS. The directed suite passed 35 tests. Ruff, scoped mypy, the
offline indexes and isolated MyST rendering passed. The follow-up above
extends the study to a recovered interior course. Use held-out shapes
to choose a transferable reach and a scientifically relevant radius range.

**Measure facing walls and check escape.** The
[paired BenchLab study](../../docs/content/benchlab/synthetic/curved_groove/opposing_walls.md)
separates a compact well from a lengthened trench with the same central
lattice cut, depth and mid-depth width. The trench has a transverse-to-longitudinal
wall projection ratio of 2.56 and a certified 136.8 Å² of projected free chords between
walls. Local signed projections characterize both bent depressions.
Depth relative to the width at half depth separates the sampled shallow
and deep cuts. The frame from the partly covered groove omits its known
covered station. In the deep bent cut, an independent exact hull check
and the public point profile establish trapping at a separate interlayer
position, between limiting radii of 5.850823 and 6.074951 Å. The replay
took 44 s and 391 MiB peak RSS on one worker. The directed Python 3.14
suite passed 64 tests. Ruff, scoped mypy and the offline indexes passed.
The study page rendered in isolation with MyST. The full site build in
`MolI_dev@3.14` stopped at the missing `sphinxcontrib-bibtex` extension.

The follow-up above extends the wall assessment between stations on the
supplied course. The covered extension retains its own course-recovery
and support checks.

**Infer local directions from the opening.** The [automatic frame study](../../docs/content/benchlab/synthetic/curved_groove/inferred_frame.md)
recovers the same course and local directions on the two matched bent
cuts at 1.4 and 1.6 Å without receiving the construction course.
The three stations are at most 0.23 Å from the supplied course
and their normals differ by at most 13.62°. The blocked chord
remains blocked. On the straight groove, the global aspect screen
of 1.5 gives a false negative. The initial local secants are 27.77°
off at its two outer stations. A clear sub-chord through all three
stations recovers the straight direction. The compact well gives
no longitudinal path. Both strict backends reproduce the six
captures and preserve their wet and dry signatures and public
parent and mouth. The one-worker replay took 38.14 s with a peak
RSS of 266,204 KiB using SciPy/Qhull and the same standalone Rust
library recorded for the open-volume study below.
The directed Python 3.14 suite passed 43 tests. Ruff, scoped mypy
and both offline indexes passed. Full CI remains for the next
validation checkpoint.

This result qualifies a frame on the tested rectangular opening planes.
With a section set one probe diameter below the opening, the straight
groove's depth-to-width ratios overlapped those of the deep bent cut.
The paired study above measures the effect of section height and the
coverage of the frame on the held-out covered groove.

**Curved groove and deep depression with opposing walls.** The
[matched bent cuts](../../docs/content/benchlab/synthetic/curved_groove/local_sections.md)
keep the roof, hull and three-segment plan fixed. The direct chord
is blocked. The entire verified band along the bend has vertical
access, including from the lower support in the deep variant.
Three local normals hit opposing walls and give the same widths
in both models at each probe. Deepening the cut adds 11.25 Å of
vertical depth. The measured depth-to-width ratios span 0.50–0.69
and 1.67–2.40 for the shallow and deep models respectively.
Their matched upper openings measure 314.932 Å² at 1.4 Å and
292.932 Å² at 1.6 Å. Both strict backends match the reference
stations and aperture bands. They preserve one `Pocket` with
one `Mouth` in each capture.

The local-capacity compatibility label is `Groove` in the shallow
model and `Pocket` in the deep one. The latter has an interior-to-gate
ratio around 1.038. Fit and escape limits coincide at the three
low sample positions in the deep model by exact upward paths.
Carry the physical distinction into [#178](https://git.uibcdf.org/MolI/topomt/issues/178).
The supplied normals establish a shape contrast and provide
reference directions for the automatic frame above. A general
refinement still needs held-out controls for depth and wall support.
The replay took 57.46 s and 393,556 KiB peak RSS on one worker
with SciPy/Qhull and the same standalone Rust library as the
previous BenchLab controls.
The directed Python 3.14 suite passed 33 tests. Ruff, scoped
mypy and both offline indexes passed. Full CI remains for the
next validation checkpoint.

**A covered stretch of the same groove.** The
[matched comparison](../../docs/content/benchlab/synthetic/partly_covered_groove/index.md)
adds 12 atoms on the original upper hull and retains the original
floor and walls. Any exit from the covered station must advance
more than 4.5 Å in x. A verified two-segment exit remains available
whenever the probe fits there, up to the common limit of 1.47410 Å.
From a positive-volume prism the roof replaces upward access with
a detour throughout the received 1.2–1.4 Å interval. Both strict
backends agree on the wet and dry signatures. Each capture has one
`Pocket` with one original mouth, followed across the two probes.
The two planar integrations agree on the original hull bands and
show a decrease in mouth area of 42.63% and 43.41%.

The compatibility catalogue's principal `Groove` becomes
`Cleft` as buriedness changes from 6 to 13 with the same floor.
This isolates a sensitivity of graph-step depth to a roof and
provides a check on the historical
[one-mouth refinement](taxonomy_architecture_decision.md#one-mouth-morphology).
Compare a curved furrow and a deep depression with opposing walls
before proposing a general geometric refinement under
[#178](https://git.uibcdf.org/MolI/topomt/issues/178).
The one-worker replay took 65.05 s at 370,180 KiB peak RSS
including both strict backends and the local-capacity diagnostic.
It used the original SciPy/Qhull path and the standalone Rust
library recorded for the open-volume replay below.
The directed Python 3.14 suite passed 44 tests. Ruff, scoped
mypy and both offline indexes passed. Full CI remains for the
next validation checkpoint.

**Vertical entry depth and sampled openings.** BenchLab now includes
the original shallow and deep bowls. The [three-system comparison](../../docs/content/benchlab/synthetic/open_depression_depth.md)
uses exact rays at 13 construction positions for 1.4 and 2.2 Å.
At 1.4 Å the central depth is 0.855 Å for the shallow bowl,
4.004 Å for the deep bowl and 3.041 Å for the groove. The two bowls
give comparable lateral spans in x and y, while the groove spans
21.498 Å along x and 3.498 Å along y. At 2.2 Å the shallow bowl
excludes every fixed roof sample. An independently checked
off-axis mouth representative still has a 0.09457 Å vertical
path, and both strict backends give the same public parent and
mouth there. The six captures agree on wet and dry signatures.
Keep a missing sampled exit separate from closure in the
[#178](https://git.uibcdf.org/MolI/topomt/issues/178) studies.
The entry depth and spans depend on the sampling frame. A general
morphology refinement still needs a curved or partially covered
control and a method for selecting spatial directions.

One-CPU runs took 6.87 s for the shallow bowl, 13.03 s for the deep
bowl and 9.57 s for the groove. Peak RSS was 306,508, 361,964 and
340,112 KiB respectively. The comparison used the same SciPy/Qhull
configuration and standalone Rust library as the open-volume study
below. The directed suite passed 35 tests in Python 3.14. Full CI
remains for the next validation checkpoint.

**Open volume and physical mouth ancestry.** The
[groove and shallow well study](../../docs/content/benchlab/synthetic/surface_groove/open_volume_ancestry.md)
adds a 1.8 Å cut to the original 1.4 and 2.2 Å models. Both
cases lose fit and the continuous proof excludes trapping in their
fixed hulls from 1.4 Å upwards. The well has one mouth at 1.8 Å
and two open descendants at 2.2 Å. The two independent hull
witnesses map to the same earlier opening. The well retains
2.44% of its starting open center volume. The groove retains
38.30% and has one opening at all measured cuts. This is a
countercontrol to the enclosed survivor in the collared well.
Both strict clipping backends agree with the reference on every
checked component and opening, and with each other on the wet
and dry signatures. The well took 151.87 s and 250,860 KiB peak RSS.
The groove took 148.22 s and 239,648 KiB. Each run used one CPU,
SciPy/Qhull and Rust library SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.
The independent well volume used 64 bits. The groove needed a finer
256-bit grid to meet the same absolute bound of 10⁻⁹ nm³.
Carry the three observables into the wet family work under
[#178](https://git.uibcdf.org/MolI/topomt/issues/178) and combine
the escape evidence with measured opening extent and wall shape.

The replay reuses the verified 1.4 Å proposal from the shared
`local_data/benchlab/` area. The well input is
`wall-opening-and-nesting-controls-2026-12-05/blind_well_d6_r6/1_4/certificate.json`
with SHA-256 `6417049118fec7343578583e97f6c5d37a11b16822d365cd8e91841d25876e20`.
The groove input is
`closure-passage-island-controls-2026-12-05/surface_groove/1_4/certificate.json`
with SHA-256 `4eddac06be812f6dbc01266f09a15ab661c93c4fa350d870ec1a7bd60d0845a6`.
Both files can be regenerated by the study command. The two
versioned downloads carry the newly checked topology and volume
identities and the public results. The directed Python 3.14
suite passed 85 tests, including both installed test backends.
Ruff, scoped mypy, both offline indexes and strict Sphinx HTML
with notebook execution disabled also passed. Full CI remains
for the next validation checkpoint.

**Volume of the selected well as the probe grows.** The
[new volume partition](../../docs/content/benchlab/synthetic/matched_well_collar/volume_partition.md)
joins public center-volume balances and independently checked
inclusions across five radii. Its denominator is the original
Pocket. At 1.171875 Å the uniform well keeps 20.8437% open.
The collared well keeps 18.7177% enclosed. At 1.328125 Å both
have two enclosed descendants, with 3.5564% and 2.7264% of the
starting volumes respectively. Selecting the upper void at that
radius gives a separate scope. It loses all fit at 1.484375 Å
in the collared well while its sibling remains. Both display
`VOI-1` at their respective captures, making this a useful control
for proof-based ancestry. Python and Rust agree with the
independent all-atom bounds and the volume witnesses. The
uniform and collared runs took 99.17 and 99.15 s at 204,340
and 208,000 KiB peak RSS, with one worker per model. Use this
support-scoped evidence in the wet family study under
[#178](https://git.uibcdf.org/MolI/topomt/issues/178).
The Python 3.14 panel passed 35 directed tests with the standalone
Rust library. Ruff, scoped mypy, the offline indexes and strict
Sphinx HTML with notebook execution disabled passed. Full CI
remains for the next validation checkpoint.

**One-mouth wells with matched centers.** The [new collar
control](../../docs/content/benchlab/synthetic/matched_well_collar/index.md)
advances [wet family interpretation](../topography_implementation_route.md#complete-the-static-dfnd-to-topography-flow)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178).
The exact fixed-center escape thresholds are 1.25 Å for the uniform
well and 1.09375 Å with the collar. The lower fit limit is still
1.25 Å in both. At 1.171875 Å the registered uniform `Pocket`
has one mouth and a volume of 0.98466 Å³. The collared `Void`
has no mouth and a volume of 0.73933 Å³. At 1.328125 Å both
lower centers overlap atoms and both interlayer anchors remain
in one of two independently verified voids. Each variant is fully
dry at 1.5625 Å. The public sample at exact uniform closure
keeps the lower contact and interlayer enclosure distinct.
Python and Rust agreed on the two six-radius profiles, checked
incidences, dry signatures and measurements. The uniform and
collared runs took 59.42 and 58.76 s at 208,384 and 199,472 KiB
peak RSS, with one worker per model. Use this control before
inferring a whole-feature trapping verdict from a single anchor.
The targeted Python 3.14 run passed 72 tests with the standalone
Rust library. Ruff, scoped mypy, offline indexes and strict
Sphinx HTML with notebook execution disabled passed. Full CI
remains for the next validation checkpoint.

**Multiscale window transfer and saved Chamber readback.** The
[multiscale study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_scales.md)
requires positive connected-volume contrast at one and two probe
diameters, with a half-diameter diagnostic. Matching canonical
models on both sides exclude symmetric sections. This excludes
the 12.5 Å neck in both reserved fixtures. It still leaves the
5 Å interior cut tied with the 10 Å construction window, even
in the single-window fixture. The repeated window control keeps
the expected ambiguity. Python and Rust agree with the independent
checker on all six measured cuts and their four mouth assignments.
The supplemental 5 Å cut misses 9.10673 Å³ of the 41.73186 Å³
reference chamber. Prediction took 55.39 s at 167,476 KiB peak RSS.
Verification took 121.42 s at 210,212 KiB for the single-window
fixture and 134.66 s at 210,784 KiB for the repeated one.
Each run used one worker.

The [saved-evaluation guard](../../tests/test_feature_chamber_evaluation.py)
exercises the [public snapshot example](../../docs/content/user/reading_topography.md#save-the-chamber-evaluation-with-its-capture)
on the paired-aperture control. The Channel ID, source and support
keys, dry banks, original mouths and both extents survive load.
The recorded volume bounds and the query replay under pm agree
with the independent reference. Coordinates and volume bounds
in the snapshot recipe use explicit nm and nm³ numeric values.
This advances support and readback under
[#37](https://git.uibcdf.org/MolI/topomt/issues/37) and
[#38](https://git.uibcdf.org/MolI/topomt/issues/38). Review
the localization under [#179](https://git.uibcdf.org/MolI/topomt/issues/179)
before general Chamber admission.

The focused Python 3.14 run passed 60 tests with the standalone
Rust library. Ruff, focused mypy, the offline indexes and the
strict Sphinx HTML build with notebook execution disabled passed.
Full CI remains for the next validation checkpoint.

**Paired apertures in one bent arm.** The [matched
study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/paired_apertures.md)
fixes the ranked-window rule before repeating the local geometry
at 7.5 and 17.5 Å. The repeated windows have identical shoulders,
area bounds and volume certificates. The selector abstains.
After widening the remote window it still abstains. The smaller
10 Å neck has a contrast interval that overlaps zero in both
variants. The 20 Å neck retains its cross-section while its
contrast changes sign from −0.13582 to +0.02303 Å³. The predicted
unique admission therefore fails in the matched control.
The prediction took 50.10 s at 166,648 KiB peak RSS on one worker.
Both strict backends and the independent checker agree on the
two cuts in each variant. The public evaluation on the parent
Channel returns two extents in both variants and a common volume
of 41.15334 Å³. The disputed volume increases from 11.54077 Å³
to 12.26981 Å³ after the remote edit. Verification took
118.38 s at 209,236 KiB for the repeated aperture and 126.75 s
at 210,760 KiB for the remote edit, with one worker per run.
The targeted Python 3.14 run passed 53 tests with the standalone
Rust library. Ruff, focused mypy and the offline indexes also
passed. Full CI remains for the next validation checkpoint.
Review the single-diameter rule and its use across serial necks
under [#179](https://git.uibcdf.org/MolI/topomt/issues/179) before
expanding Chamber registration under [#38](https://git.uibcdf.org/MolI/topomt/issues/38).

**Area ranking on a reserved extended arm.** The [new bent-arm
replay](../../docs/content/benchlab/synthetic/chamber_with_four_windows/ranked_window.md)
freezes the rule suggested by the moved-window panel. It chooses
the smallest supported section only when its upper area bound is
below all compatible alternatives. It selects the independently
verified 7.5 Å window and abstains on the uniform tube.
The 10 Å absolute area minimum is excluded by the volume contrast.
All four cuts preserve the original mouth assignments. The selected
cut recovers 41.15334 Å³. The 2.5 Å and 5 Å cuts miss 15.25504 Å³
and 4.55337 Å³. The 10 Å cut adds 1.21702 Å³. Prediction took
32.05 s at 165,420 KiB peak RSS. Verification against the independent
checker in Python and Rust took 142.52 s at 207,588 KiB. Both
used one worker. The scoped Python 3.14 runs cover 49 distinct checks,
including the frozen archive and the public chamber and junction queries
with the standalone Rust library. Ruff, focused mypy and the offline
indexes pass. Full CI remains for the next validation checkpoint.
This is one reserved input with a supplied straight
leg. Transfer to different layouts and ambiguous multi-window parents
under [#179](https://git.uibcdf.org/MolI/topomt/issues/179)
remains the next step before expanding registration under
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

**A moved window and a separate neck, 22 December 2026.**
The [matched bent arms](../../docs/content/benchlab/synthetic/chamber_with_four_windows/relocated_window.md)
freeze the one-probe-diameter rule before moving the reference
window to 5 Å and changing only the distal neck at 7.5 Å. The
rule excludes the distal cut in both variants and retains the
old and moved windows. The uniform tube also gives no selection.
The independent checker verifies the same four original mouths
and five surviving pieces on each of the six cuts. Both native
backends agree with the checked results. The old cut loses
6.72682 Å³ of the 32.62512 Å³ reference chamber in both variants.
The distal cut adds 2.28980 Å³ with the original neck and
1.21702 Å³ with the narrower neck. The prediction took 21.06 s
at 164,748 KiB peak RSS. Verification took 160.98 s at
210,192 KiB. Each phase used one pinned CPU and one numerical
thread. The targeted Python 3.14 run passed 44 tests with the
standalone Rust library. Ruff, focused mypy, the offline
indexes and the strict HTML build with notebook execution disabled
also passed. The full suite and CI remain for the next validation
checkpoint. Report the alternatives through [#179](https://git.uibcdf.org/MolI/topomt/issues/179)
and keep automatic nonaxial chamber registration under
[#38](https://git.uibcdf.org/MolI/topomt/issues/38).

**A chamber window and a competing distal neck, 22 December 2026.**
The [reserved bent arm](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_window_selection.md)
has a smaller section at 5 Å, downstream of the independently
checked window at 2.5 Å. Both cuts preserve all four original
mouths and both native backends reproduce the checked volumes.
Choosing the distal cut admits 1.21702 Å³ of arm, or 7.35% of the
reference chamber volume. The frozen two-scale rule retains both
extents. The short local models coincide between the calibration
window and a uniform tube. A diagnostic at one probe diameter
gives opposite inward–outward volume contrasts at the two
held-out cuts. The moved-window experiment above tests that
scale prospectively. [#38](https://git.uibcdf.org/MolI/topomt/issues/38)
and [#179](https://git.uibcdf.org/MolI/topomt/issues/179) retain their
separate relation and localization scopes.

The prediction ran in 17.32 s at 164,872 KiB peak RSS. Verification
with both backends took 48.82 s at 188,996 KiB. Both used one pinned
CPU and one numerical thread. Forty-seven focused tests passed
with the standalone Rust library available in isolated scratch.
Ruff, focused mypy and both offline indexes passed. The strict
Sphinx HTML build verified the two downloads with notebook
execution disabled.

**Nonaxial chamber alternatives, 22 December 2026.** The
[admission controls](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md)
verify that several east cuts independently delimit a connected center with
identical arm ownership and different volumes. The study preserves common and
disputed support through the [public chamber query](../../docs/content/user/reading_topography.md#how-much-of-a-chamber-is-shared-by-several-cuts).
The two-scale sustained-narrowing selector missed the construction window
by 0.625 Å on all three controls. The
[stage 6 family review](stage_6_family_coverage.md) records the scopes still
needed for catalogue and nested-feature admission.

**Registered axial chambers, 22 December 2026.** The
[containment delivery](registered_axial_chambers.md) registers two bounded
Chambers explicitly and keeps each chamber's original Mouth and portal as
evidence under [#38](https://git.uibcdf.org/MolI/topomt/issues/38). The bend and
four-window replays qualify nonaxial section evidence. Wider automatic
admission requires selecting a nonaxial chamber boundary and verifying its
extent on a held-out input. The catalogue review keeps whole-feature names
and route- or probe-specific observations distinct. Its broader tests
remain tracked in the [stage 6 closeout](stage_6_closeout.md#remaining-research).

**Captured spatial references, 22 December 2026.** The first
[#37](https://git.uibcdf.org/MolI/topomt/issues/37)
[spatial support contract](../topography_spatial_support.md) binds the
channel and its Mouths to the captured mesh/query and distinguishes the
two chamber extents within the same context. Test the registered relation
contract under [#38](https://git.uibcdf.org/MolI/topomt/issues/38) next.
Use the two chambers to check that disjoint clipped extents can share
native wet-region IDs and still have unambiguous containment evidence.

**Delimited axial chambers, 21 December 2026.** The
[chamber motifs](axial_chamber_motifs.md) retain both connected
extents, clipped wet volumes, the original mouths and their
interior portal. An original wet region can contribute to both
motifs. Each chamber can now be addressed by its clipped spatial
reference while remaining a motif on the channel.

**Axial capacity on matched rings, 21 December 2026.** The
[public certificate](public_axial_capacity.md) localizes both
cores and the central throat of the two-chamber tube. The independent
validator agrees on both meshes at the passing and failing throat
radii, which are adjacent binary64 values. The physical alternative
route uses the same limiting point. The [section partition](physical_section_partition.md)
at that throat now provides the evidence for the two
measured chamber extents.

**Wall inference and motifs, 21 December 2026.** The
[inference query](public_wall_separator_inference.md) resolves the
separator from two supplied basin tracks and admits a wall-pass
motif when the event's two atoms bound the joining gap and support
positive wall area at its wet regions. It retains the paired
and detached walls as ambiguous sectional alternatives.

**Wall events on supplied separators, 21 December 2026.** The
[public result](public_wall_events.md) isolates the raised-wall
openings, inclined wall reclosure, coincident contacts and changes
of the hull boundary. It binds neighboring gap samples to the
original support. The inference uses these observations to admit
or defer the local motif.

**Layer passage from a registered feature, 21 December 2026.** The
[public panel](public_layer_passage.md) transfers raised, inclined,
paired and staggered wall observations, including a change of hull
face. It exposes every gap of the supplied separators at each level
and retains section and cap connectivity for the catalogue review.

**Complete dry sweep from a window, 21 December 2026.** The
[volume enclosure](slab_past_beach_results.md) covers all 586 original dry
cells in the two frozen controls and establishes which are reached.
Three reached targets have no shore on the selected parent. The total
volume intervals retain their precision status and provide the baseline
for refining bounds along a route.

**Local probe-body reach, 21 December 2026.** The
[two route windows](slab_probe_body_results.md) preserve original wet and
dry supports and certify contact with atoms outside the center support.
The tube has structural shores beyond the body's reach and reachable
polygons outside the structural slice. The archive bounds a positive
past-beach contribution in 13 distinct dry cells per control. Next bound
the full swept union with all eligible dry targets, or transfer the wall
pass checks to noncoplanar geometry.

**Matched lattice through-routes, 21 December 2026.** The
[transfer](paired_lattice_route_coverage_results.md) finds a short
confined entrance and a long laterally accessible stretch in both
original 0.4 Å lattices. The transition bounds overlap. Next compare
probe-body reach on a confined tube stretch and an exposed stretch of
the crossing. Keep the measured supports and atom roles explicit.

**Continuous route coverage, 21 December 2026.** The
[complete-route profiles](route_window_coverage_results.md) use common
inner and enclosing outer slabs to bound each interval at a probe
diameter. The through-route stays laterally confined in the dense tube,
opens sideways in the middle of the crossing and has continuous upward
access in the groove. The lattice controls preserve unresolved transition
lengths. Refine those bounds if needed and carry the separate probe-body
and noncoplanar wall-transfer checks forward.

**Repeated exact anchors, 21 December 2026.** The
[receiving study](../archive/dfnd_prepared_anchor_queries.md) validates
conservative cell filtering and exact sphere fit in route and section
queries. The T-Rux locator returned the same incidences within a mixed
route query. The complete profile showed no repeatable time saving from
the locator on this workload, so the delivered filters close #199.

**Window scale and terminal roles, 21 December 2026.** The
[frozen policy and replay](route_window_policy_results.md) use a probe
diameter as the primary reporting scale at a supplied station and retain
the fixed and wider outcomes where they differ. The reserved rectangle
confines the center in a one-diameter window while the fixed 3 Å window
admits the independent side path. Original facet and patch roles separate
ends and lateral exits even inside one physical opening. Continue with
selection of intervals along verified routes and keep the separate
body-reach and noncoplanar wall-transfer checks.

**Access at different scales along a route, 21 December 2026.** The
[route profile](route_access_profile_results.md) verifies the supplied
polyline and recovers independently supported bounded access, original
exits, curved walls and dry banks on four controls. The nested lattice
and crossing windows show why local observations need an explicit scale
and why overlapping lengths cannot be added. For a route-wide criterion,
freeze a candidate scale and terminal-side policy before testing new
geometries. Preserve the separate body-reach and chart transfer checks.

**Physical wall and structural dry support, 21 December 2026.** The
[slab boundary option](slab_boundary_results.md) associates each
bounded piece with physically limiting sphere patches and original
dry banks across clipped wet–dry faces. The central tube and groove,
lattice lane and crossing distinguish wall area, enclosure and
structural incidence. The route profiles reuse these data while body
reach and catalogue review retain their own checks.

**Connected section and slab access, 21 December 2026.** The
[parent query and panel](connected_section_access_results.md) reproduce
the turns missed by straight rays, the blocked narrow slab at the
crossing, and the change from four isolated lattice lanes to one piece
reaching 16 original openings. Virtual cap contacts retain distinct
identities. The [boundary evaluation](slab_boundary_results.md)
now matches the physical wall and structural contacts on selected
slab controls.

**Public section exit panel, 21 December 2026.** The
[five milestones and results](public_section_exit_results.md) deliver an
opt-in parent query. Both strict backends match all 108 ray decisions
against independent finite geometry on the tube, groove, three lattices,
crossing and shifted aperture. The terminal sides remain distinct even
when they share one opening. Preserve the tangent and bent-path controls.
The [connected panel](connected_section_access_results.md) now resolves
selected cases with missed directions.

**Coplanar surface passes on the registered parent, 21 December 2026.**
The [query and replay](surface_wall_sweep.md#registered-parent-query)
keep the original tied passes, recover the earlier single pass on the
moved row and certify wall-layer separation at 0.5 Å for the detached
banks with interior communication. Preserve the raised-wall and overhang
controls for transfer. The [section exit panel](public_section_exit_results.md)
now checks confinement and finite passage separately on the tube, groove
and lattices without catalogue changes.

**Public sampled capacity motifs, 21 December 2026.** The
[parent query](tube_core_fields.md#registered-capacity-motifs-and-interior-joins)
recovers two sampled lobes, separate exterior access and a bracketed
interior join on both meshes of the two-chamber tube.

**Public depth motifs, 21 December 2026.** The
[parent query](tube_core_fields.md#registered-depth-motifs) recovers
the depth core on both meshes of the two-chamber tube and preserves
the tied saddle passes on the blind control. Surface passes retain
their wall-continuity controls.

**Inferred Channel motifs, 21 December 2026.** The
[public query](public_channel_motifs.md) generates wall-centered and
turning-route proposals and verifies their cuts. The same parent entry
point resolves the matched crossing, linked pair and straight-corridor
side branches. The catalogue records their supporting geometry as native
motifs on the Channel. The next broader stage 6 review covers
[cores and saddles](feature_and_motif_development_plan.md#read-cores-and-saddles-on-the-parent-feature)
and [passage and confinement](taxonomy_architecture_decision.md#passage-and-confinement).
Keep the new junction results as regression controls during those reviews.

**First public junction evaluator, 21 December 2026.** A registered
three-mouth `Channel` now returns physical extents, original arm
incidence and optional volume bounds for a supplied center and named
cut alternatives. Use the [parent evaluation record](public_junction_evaluation.md)
for the reproducible readbacks and the original recorded comparison.

**Stage 5 acceptance, 21 December 2026.** The
[side-root replay](inferred_side_roots.md) completes the pending
straight-corridor controls, including the opposite single-window
root and the separate void after both closures. Start stage 6
with a bounded result on the parent `Channel` from its feature ID.
Check its physical support, distances, alternatives and explicit
unavailability before reviewing a richer feature hierarchy.

**Inferred boundaries on the crossing and linked pair, 21 December 2026.**
The [physical cut study](inferred_junction_boundaries.md) recovers the
construction centers, original arms and the paired connector. A
one-radius cut leaves four extra pieces on both lattices. The first
passing sampled choice, at five quarters of a radius, improves the
assignments against the independent volumes. The
[side-root follow-up](inferred_side_roots.md) carries this comparison
to the existing blind and returning controls.

**Bounded junction decision, 21 December 2026.** The
[panel](junction_decision.md) supports a result on an existing
three-mouth parent with its original arms, common volume and
admissible boundaries. The [linked-junction](inferred_junction_boundaries.md)
and [side-arm](inferred_side_roots.md) studies add the corresponding
physical evidence for those controls.

**Turning routes and radius sensitivity, 21 December 2026.** The
[turning-route study](turning_routes.md) localizes both doglegs at
0.722 Å and identifies four admissible extents per nominal geometry.
With the larger west probe, both fixed near cuts still separate the
three original arms and both fixed far cuts lose the corresponding
west-arm section. Centered corridor fits remain more accurate on
the Y control. Use the [stage 5 comparison](#stage-5-evidence-and-remaining-decisions)
to evaluate wall and route evidence together on the registered controls.

**Physical corridor localization, 21 December 2026.** The earlier
[corridor geometry study](corridor_core_localization.md)
recovers the Y center at 2.35 Å where the original graph cuts isolate
satellite regions. Its independent tests preserve four distinct central
extents. The straight inward fit on the west dogleg abstains when the
approaches disagree.

**Direct arm incidence and localization, 21 December 2026.** The
[terminal incidence study](terminal_incidence.md) accepts two extents
on each unequal fork and four extents on each staggered chamber before
local checks. At 2.35 Å the Y needs physically supported localization
of the center in addition to a valid arm grouping. Compare a core
derived from approaching corridors and wall evidence with the
existing graph witness and the reserved junctions.

**Which cuts delimit the same support, 21 December 2026.** The
[boundary-alternative study](boundary_alternatives.md) measures overlap
within each captured radius and retains every original mouth. Use the
actual arm grouping as the first gate for a candidate. Score alternative
extents that pass that gate by their exclusive volume and local wall
evidence. Compare the remaining choices on the unequal-arm junction and
the staggered chamber before registering a subordinate feature.

**Joint physical boundaries, 21 December 2026.** Start with the
[joint partition record](joint_physical_partition.md). The four
synthetic cases demonstrate conditional spatial delimitation inside
one captured parent. Next compare alternative extents on the same
feature across radii and qualify family-specific containment before
registering children. Keep volume optional and investigate the
integration cost if repeated measurements become necessary.

**Current handoff, 20 December 2026.** All
[21 planned profiles](wet_feature_delivery.md#1-establish-the-public-baseline)
have passed the incidence and transfer checks. Fifteen use the molecular
entry point across nine systems, including the [first five profiles](#five-molecular-profiles),
[two shells](#two-shells-and-a-reporting-filter) and
[both Y probes](#three-physical-ends-among-nine-mouths) followed by the
[tube, groove and two lattices](#six-molecular-wall-profiles). The
[six window profiles](#the-four-window-center-across-probe-radii)
use the adapter with provided atomic radii.

The [common face inventory](#common-face-inventory) now passes the
structural controls for step 2a, including all 21 profiles.

**Checked on the selected controls, [2b, measurements on a selected support](wet_feature_delivery.md#2b-measure-the-selected-support).**
The [first reader and numerical checks](feature_center_volume.md)
give 43.118894 Å³ of probe-center volume in `separated_gates` at
1.0 Å and 15.988678 Å³ for each pocket at 1.4 Å. Start with
`topo.get_feature_center_volume(feature_id)` in the [worked example](../../docs/content/user/reading_topography.md#how-much-space-belongs-to-each-pocket).
The [tests](../../tests/test_feature_center_volume.py) match the
captured region witnesses, signed moments, independent box enclosures
and an analytic control. The two graph backends use one on-demand Python
integral. Detection and feature promotion are unchanged.

**Centroid and free probe position.** The [next measurement](feature_centroid.md)
adds `include_centroid=True` to the same reader. It recovers the blocked
centroid of the connected gates at 1 Å, the two free centroids at 1.4 Å
and the blocked mean inside the island at both probes. All 40 fixed
box unions pass on the original graphs. Use the [reader example](../../docs/content/user/reading_topography.md#can-i-place-the-probe-at-the-centroid)
and [tests](../../tests/test_feature_centroid.py) to distinguish a
volume mean from a usable free point.

**Free area of exterior openings.** Use `topo.get_feature_opening_areas(feature_id)`
to trace [each contribution](feature_opening_areas.md) from its local
region to the physical opening and parent. The gates give 71.839786 Å²
at 1.0 Å and 26.024338 Å² per pocket at 1.4 Å. The regular tetrahedron
has four physical openings without a registered mouth at 1.2 Å and
exactly zero open area at 1.4 Å. The [tests](../../tests/test_feature_opening_areas.py)
also recover all six archived well, groove and tube profiles.

**Curved wall and atomic contact areas.** Use
`topo.get_feature_wall_areas(feature_id)` for the [two surfaces](feature_wall_areas.md)
by source atom and region. The [controls](../../tests/test_feature_wall_areas.py)
recover four contributing atoms per gate pocket at 1.4 Å, the remote
fifth atom before tangency and all seven archived parents. The
[moving-wall check](../../tests/test_feature_moving_wall.py) passes
through loss of fit on the full-precision regular tetrahedron.
Read [limiting contacts](feature_atom_contacts.md) separately when
points and curves matter. The [lining convention](wet_feature_delivery.md#which-boundary-atoms-belong-to-this-finding)
remains open.

**Both volume balances pass on the selected controls.** The
[whole-hull reader](center_volume_balance.md) includes filtered components.
Use `topo.get_center_volume_balance()` to recover the three volumes
for the [two shells](#two-shells-and-a-reporting-filter). Eleven archived
profiles and the three molecular readings pass. The analytic tetrahedron
check now crosses both loss of access and disappearance of fit. The
original ball and molecular radii remain separate. Neither balance
qualifies general feature segmentation or an arbitrary spatial clipping API.

**Checked on the selected controls, [2c, body reach](wet_feature_delivery.md#2c-measure-body-reach-on-demand).**
The [local beach reader](local_beach_existence.md) agrees with the
validator on all 280 incident pairs in the groove and narrow tube.
The 130 reached pairs correspond to 129 polygons across four profiles.
Use `topo.get_feature_local_beaches(feature_id)` and retain the
separate [threshold and budget controls](../../tests/test_feature_local_beaches.py).

The [component reader](feature_shore_reach.md) preserves those decisions
and recovers the 22 additional polygons in the reference. Use
`topo.get_feature_shore_reach(feature_id, piece_id=...)`. All 127
polygons reached from both groups have a shared placement witness.
The two centers are in distinct carriers of the same finite component.

The [shore area reader](feature_shore_areas.md) reproduces the two
reference intervals for union and overlap, with an additional refinement
on the groove. Run the [worked example](../../docs/content/user/reading_topography.md#how-much-surface-does-the-probe-cover)
using `topo.get_feature_shore_areas(feature_id, piece_id=pid)`.

The [whole-feature measurement](feature_shore_coverage.md) recovers
the 151 reached polygons among 279 observations, including the
127 shared patches. On the tube at 1.2 Å four polygons need extra
target refinement. Use `topo.get_feature_shore_coverage(feature_id,
refine_depth=17)` and inspect `remote_only` in the
[groove example](../../docs/content/user/reading_topography.md#how-much-surface-would-a-local-calculation-miss).
Positive reach and width acceptance are separate decisions.

The [dry cell reader](feature_dry_sweep.md) passes both passage targets,
analytic cuts, lens, capsule, the two-shore control and the sealed
target without a shore. Use `topo.get_feature_dry_sweep(feature_id,
tetrahedron_id=tid)` as in the [groove example](../../docs/content/user/reading_topography.md#how-far-does-the-probe-enter-a-dry-cell).

The [past-beach reader](feature_past_beach_volume.md) passes the
small controls and both frozen passages. All 1,106 dry cell decisions
match, including 38 reached cells without a shore and 33 excluded
neighbors. Use `topo.get_feature_past_beach_volume(feature_id)`.
The [worked example](../../docs/content/user/reading_topography.md#how-much-would-we-miss-by-looking-only-at-neighboring-cells)
starts with the cheaper `max_steps=0` survey. Check the aggregate
width and the list of undecided cells separately.

The [full sweep](swept_volume.md) includes wet carriers, even those
outside the selected parents' center support. The six-atom gates give
one component at 1.00 Å. At 1.40 Å the two pockets' sweeps overlap in
B and D. At 1.60 Å they are disjoint. The
[reader example](../../docs/content/user/reading_topography.md#can-two-disconnected-pockets-reach-the-same-place)
uses `topo.get_swept_volume(feature_ids, depth=12, max_width=...)`.
Inspect overlap independently of union and of center connectivity.

**Checked on the selected controls, [2d, atom roles](wet_feature_delivery.md#2d-attribute-the-boundary).**
Use `topo.get_feature_atom_contacts(feature_id)` to recover support,
atoms with wall area and atoms the probe can touch. The [reader](feature_atom_contacts.md)
distinguishes the two gate pockets despite identical vertex lists.
The isolated tip and quarter circle have zero area. On the groove at
2.2 Å the vertex list would miss 22 of 40 wall atoms. Keep the existing
atom lists and review the lining convention before changing any defaults.

**In progress, [opening, passage and confinement](wet_feature_delivery.md#3-distinguish-opening-passage-and-confinement).**
The [fixed-position reader](probe_access_profile.md) follows the shell
origin through opening, enclosure and exclusion. The well, groove,
flasks, gates and thin tube supply contrasting results. No names changed.
The [boundary passage reader](boundary_passage.md) passes the tube,
cubic lattice and separated gates. At 0.4 Å the [thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md#where-can-the-probe-leave-sideways)
has two lateral exits and a verified 3 Å central barrier. Selected
end-to-end communication survives through the 1.4 Å sample.
The [fixed-point query](point_passage.md) matches all 16 lattice cuts
and the four side-arm states. Only two open gates allow a detour.
Intersect the actual carrier with the section. A box around each
carrier obscured the verified return route.
The [toroidal control](toroidal_circuit.md#fixed-points-across-the-transition)
retains passage between fixed points after losing winding. The
[asymmetric dumbbell](point_passage.md#changing-the-physical-probe)
separates its two free centers when the throat closes. The selected
controls pass in Python and Rust.

**In progress, [localization within a component](wet_feature_delivery.md#4-localize-structures-within-a-component).**
The [reserved unequal junction and bend](unequal_arm_junction.md) match
the independent opening inventories in Python and Rust. Both thinned
graph cuts recover the three arms and pass both witness tolerances.
The outer caps isolate those arms, but the resulting central supports
add more volume outside the reference than the graph cuts. The bend
has two mouths and the selector abstains. The [narrow-arm intervention](unequal_arm_junction.md#controlled-narrowing-of-the-west-arm)
reduces the distal section area with both the graph cut and the
reconstructed caps in the same positions. The [two nearby forks and
the true four-arm crossing](paired_junction_corridor.md) have
different mouth incidences at their central sections.
Thinning orders agree on branch identities and differ in connector
extent. At the merged widths nearly all of the reference connector
belongs to the single junction band. Keep the junction and corridor
scores separate when considering a new selector. Discuss any change
to the catalogue first.
The [capacity and depth control](tube_core_fields.md) confirms two
physical capacity peaks and a maximal hop-depth plateau at the
throat. Its extent changes across meshes of identical free space.
The [wall pass control](surface_pass.md) recovers two tied apertures
along the designated wall and a shorter interior route. All three
take five crossings and share the same depth plateau. The
[wall-height sweep](surface_wall_sweep.md) locates both tied passes
automatically and recovers their order after moving the northern
row. The [detached-bank control](interior_wall_join.md) retains
the five-crossing interior join and certifies separation in a
0.05 nm wall layer. The graph depth join agrees with the case
that has surface passes. The [raised-wall transfer](raised_wall_pass.md)
finds a real pass between noncoplanar sites with a checked
monotone sequence of sections and positive native wall support.
The [overhang transfer](overhang_pass.md) resolves the opening,
closure and reopening on a supplied separator. The closed
horizontal slice coexists with a connected volume below it.
The [displaced separator](displaced_separator.md) recovers its
offset and transition heights from DFND proposals within one
declared orientation. The [oblique separator](oblique_separator.md)
recovers orientation and offset from a discrete set of vertical
wall proposals. It preserves the distinction between slice closure
and connected volume and abstains on the detached banks. The
[off-center witnesses](oblique_separator.md#transfer-to-off-center-basin-witnesses)
recover the same separator and all three transitions across the
two basins. The same-basin pair yields no separator. The
[paired overhangs](oblique_separator.md#two-equally-ranked-physical-walls)
retain both tied walls and independently check three witness
regions in the closed slice. The
[staggered openings](oblique_separator.md#staggered-openings-and-a-path-that-changes-height)
resolve each local wall in the registered window and
certify a path that changes height with no through passage on
any horizontal slice in the cap. Exact events at a window limit
are recorded separately. Uncertain events overlapping a limit
still yield an unresolved proposal. The
[inclined overhangs](oblique_separator.md#supplied-planes-that-lean-with-height)
verify the sweep on two supplied nonvertical planes and find
gaps whose witnesses fail to connect the two basins. The
[restricted plane search](oblique_separator.md#infer-the-lean-and-offset-in-a-prescribed-direction)
recovers lean and offset in a family with a given horizontal
direction, including a reserved opposite lean. The
[joint plane search](oblique_separator.md#infer-yaw-and-lean-together)
recovers both angles and the offset for mixed walls with the
same active transverse sides throughout the window. The
[changing footprint](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/switching_footprint.md)
also verifies an exact transition between two hull faces in a box.
[The same delivery](motif_extent_delivery.md) audits room and fork ownership
and checks a first axial query. More general separating supports remain open.
Numerical precision on larger sweeps and narrow coverage intervals
remain outside the present evidence.

Preserve the [twelve original observations](../../docs/content/benchlab/synthetic/public_projection_audit.md)
under their original policies. Record the explicit
`shared_faces` and `positive_area` runs separately. Keep supplementary
controls outside this count, including the [disjoint body sweeps](wet_feature_delivery.md#2c-measure-body-reach-on-demand)
at 1.60 Å in `separated_gates`. The 1.40 Å geometry also permits
overlapping sweeps. Quantitative body reach belongs to step 2c.

Track [coverage](wet_feature_delivery.md#coverage-matrix) independently
of the two research counters. Include [structural contacts](wet_feature_delivery.md#contacts-on-the-common-subdivision),
[coast, shore, beach and past-beach](wet_feature_delivery.md#recover-the-coast-shore-beach-and-past-beach)
and [atom roles](wet_feature_delivery.md#which-boundary-atoms-belong-to-this-finding).
The [Y spacing control](#common-planes-on-the-y) is complete for this geometry.

### Common face inventory

**16 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#38](https://git.uibcdf.org/MolI/topomt/issues/38) and
[#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [two readers](strict_contact_contract.md#read-contacts-from-either-side-of-the-adapter)
join structural contacts to the captured local owners. A polygon can
be blocked, open to another component or shared between components.
Neither reader adds a child, a contactable atom or a physical area.

* [Separated gates](../../tests/test_feature_face_contacts.py). At
  1.0 Å the four internal crossings permit a detour around the blocked
  central edge. At 1.4 Å the same four structural contacts carry two
  crossings for each pocket. Each parent sees ten pieces, including
  two with passages only for the other parent. Four exterior triangles
  have one patch per owner. Each parent has six exterior patches
  forming a single mouth. The [example](../../docs/content/user/reading_topography.md#can-two-pockets-share-a-face)
  starts from the public IDs.
* [Mesh controls](../../tests/test_dfnd_contact_controls.py). Changing
  one diagonal splits a square into four pieces while preserving
  coverage, even on a blocked interface. In the seven-site octahedron,
  the independent whole-hull certificate and the strict graph give
  eight regions and eight openings. The twelve internal polygons are
  blocked. Cells sharing only a vertex or edge have no face entry.
* [Passage replay](../../tests/test_dfnd_contact_review.py). Across
  both probes in the groove and narrow tube every incidence agrees
  with the solid-neighbor table including mixed neighbors. At 1.4 Å
  the groove has 74 shores. Four wet–wet pieces have no passage,
  91 have one and two have two each. All four dry policies give the
  same geometry and passage owners. Preserve the two bank depths
  and a missing wet source in the fully dry control.
* [Full replay](../../tests/test_face_contact_panel.py). On the 15
  molecular and six adapter profiles, compare the received model and
  native records to the frozen panel. Recover each original face by
  exact vertex identity or by summing the absolute projected areas
  on all three coordinate planes. Check each ordinary patch or seam
  once across all reported parents. Both Python and Rust passed.
  This checks transfer and coverage using the previous model-specific
  references. It supplies no new physical area or morphology verdict.

On Ixtlilton (Xeon E5-2630 v4, base `8b6737b`, Python 3.14.10,
NumPy 2.5.5, SciPy 1.18.1), build each captured strict query once
with the locked offline Rust extension and geometric dry policy.
Use the panel inputs in this order, with nm, ps and radians. Time
the inventory then the first registered parent with `perf_counter`,
four times per input. Each entry gives first call / median of the
remaining three, in ms. Each call reconstructs the subdivision.
These are local observations on a shared host.

| Input | Probe (Å) | Full inventory | One parent |
| --- | ---: | ---: | ---: |
| Separated gates | 1.0 | 5.60 / 1.84 | 1.90 / 1.86 |
| Separated gates | 1.4 | 1.84 / 1.84 | 1.85 / 1.83 |
| Narrow dense tube | 1.4 | 69.34 / 68.32 | 40.38 / 40.89 |
| Surface groove | 1.4 | 202.23 / 204.92 | 142.32 / 141.77 |

The timed process including model checks took 8.48 s and peaked at
315856 KiB RSS. One CPU, one worker, one numerical thread, 4 GiB
address space, 120 CPU seconds and 135 wall seconds per process.
The four serial groups below passed 47, 58, 17 and 18 tests in the
source checkout. The 17 panel tests include both three-probe window
series. Full-suite, installed artifact and platform checks remain
with the regular checkpoint.

```bash
python -m pytest --noconftest --receptor=llm tests/test_feature_face_contacts.py tests/test_dfnd_contact_controls.py tests/test_dfnd_contact_review.py
python -m pytest --noconftest --receptor=llm tests/test_reading_topography.py tests/test_dfnd_documentation.py tests/test_feature_depth_profile.py tests/test_dfnd_shared_faces.py tests/test_channel_mouth_profile.py
python -m pytest --noconftest --receptor=llm tests/test_face_contact_panel.py
python -m pytest --noconftest --receptor=llm tests/test_comparative_findings.py tests/test_reporting_protocol.py tests/test_public_projection_audit.py
```

### Six molecular wall profiles

**16 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#180](https://git.uibcdf.org/MolI/topomt/issues/180) and
[#194](https://git.uibcdf.org/MolI/topomt/issues/194).**
The [reader](../../docs/content/benchlab/synthetic/wet_feature_baseline.md#can-the-probe-leave-from-here)
and [runner](../../devtools/benchlab/wet_wall_baseline.py) complete
the first panel. Each row below has one finite physical component.
For each probe, verify the complete power-cell certificate and the
local geometry on the received model before either molecular query.
Read the registry independently, then compare native regions and hull
patches against exact reference witnesses. Match each physical
opening to its public support and optional mouth, including the
independent hull point in every one of the 49 lattice openings.

| System | Probe (Å) | Local regions / hull patches | Openings / mouths | Max depth (hops) | Stations with local escape |
| --- | ---: | ---: | ---: | ---: | ---: |
| Narrow tube | 1.2 | 57 / 2 | 2 / 2 | 20 | 0 / 7 |
| Narrow tube | 1.4 | 43 / 2 | 2 / 2 | 21 | 0 / 7 |
| Groove | 1.4 | 64 / 14 | 1 / 1 | 4 | 7 / 7 |
| Groove | 2.2 | 33 / 10 | 1 / 1 | 4 | 7 / 7 |
| Regular lattice | 0.4 | 160 / 118 | 49 / 0 | 2 | 7 / 7 |
| Displaced lattice | 0.4 | 468 / 77 | 49 / 49 | 8 | 7 / 7 |

**Exact model.** Keep the [survey](../../docs/content/benchlab/synthetic/local_exits_and_walls.md)
intact. The tube uses all 81 source IDs and full-precision positions
from the fixture. Its received argon radius exceeds the surveyed one
by exactly 2⁻⁵⁵ nm. Use the output proofs in the [tube capsule](../../docs/content/benchlab/synthetic/artifacts/tube_reference_comparison_v1/README.md).
Rechecked both paths, both 31-facet covers and all 168 rays. Every
first-contact distance interval changed. Every first-hit atom set
agreed. The other four profiles use their catalog PDBs and retain
the survey model digests and all 336 first-event bounds.

**Public boundary.** Openings and parent links pass independently
of the local escape measurement. The latter is available in BenchLab
only. The [tests](../../tests/test_wet_wall_baseline.py) exchange two
valid witnesses, corrupt a patch, a location or an exit and substitute
the older tube model. The channel profiles pass on 200 tube and 22,932
displaced-lattice region–mouth pairs under the uniform-crossing walk.
Matching the [area study](../../docs/content/benchlab/synthetic/pathological_jittered_cube/lattice_exposure.md)
by model, parent and patches identifies the broad opening as 10
(regular, no mouth) and 16 (displaced, `MOU-16`). The seven displaced
stations belong to six local regions. Each region gives this mouth
the largest individual probability, always below one half. Keep that
finding tied to the jump rule. The different lattice families remain
under morphological review. No production rule or default changed.

**Panel coverage.** Incidence and transfer pass on 15/15 molecular and
6/6 adapter profiles. Equal-system means are 100% for nine molecular
systems and 100% for two adapter geometries. The
[panel regression](../../tests/test_wet_feature_baseline.py)
counts 57 finite components, 132 physical openings, 78 registered mouths
and 24,199 region–mouth pairs across probes. The size filter, alternate
units and additional backends add no profiles. Independent morphology
remains pending for all 20 nonempty profiles and inapplicable to the
empty tetrahedron. Both research counters are unchanged.

**Replay.** Use a fresh scratch directory `T`. The tube needs only
versioned files. For the other cases omit `--certificates` to construct
new proofs instead of verifying the shared copies. The archived model
and certificate digests identify the evidence used here.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
python -m devtools.benchlab.wet_wall_baseline straight_tube_narrow_dense --backend python --backend rust "$T/tube.json.gz"
python -m devtools.benchlab.wet_wall_baseline surface_groove --backend python --backend rust --certificates "$D/closure-passage-island-controls-2026-12-05" "$T/groove.json.gz"
for case in pathological_perfect_cube pathological_jittered_cube
do
    python -m devtools.benchlab.wet_wall_baseline "$case" --backend python --backend rust --certificates "$D/thin-tubes-and-cubic-lattices-2026-12-05" "$T/$case.json.gz"
done
```

Both source backends agreed on all six records. Times in seconds
sum each system's probes. The query includes substrate, decomposition
and dispatch with registration. The local column includes the optional
ray and station measurements. Passage checks replay the finite walk.

| System | Backend | Query | Substrate | Decomposition | Dispatch | Reading | Witnesses | Local | Passage |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Tube | Python | 2.098 | 0.222 | 1.788 | 0.089 | 0.023 | 3.717 | 2.557 | 0.006 |
| Tube | Rust | 1.177 | 0.200 | 0.931 | 0.046 | 0.021 | 3.827 | 2.517 | 0.006 |
| Groove | Python | 2.754 | 0.463 | 2.152 | 0.140 | 0.005 | 4.616 | 4.613 | — |
| Groove | Rust | 2.078 | 0.437 | 1.539 | 0.102 | 0.003 | 4.382 | 4.799 | — |
| Regular | Python | 0.793 | 0.101 | 0.624 | 0.068 | 0.004 | 2.844 | 1.540 | — |
| Regular | Rust | 0.419 | 0.089 | 0.303 | 0.027 | 0.002 | 2.728 | 1.294 | — |
| Displaced | Python | 3.256 | 0.249 | 2.844 | 0.163 | 0.341 | 30.103 | 1.659 | 0.243 |
| Displaced | Rust | 0.727 | 0.102 | 0.590 | 0.035 | 0.058 | 17.362 | 1.743 | 0.264 |

On Ixtlilton the source run used TopoMT base `2868662`, Python 3.14.10,
NumPy 2.5.5, SciPy 1.18.1 and the locked offline Rust build. The editable
MolSysMT and PyUnitWizard imports reported `0.23.0+1045.gbe9aadc06`
and `0.29.5+5.g4b68ca4`. At review their checkout heads were
`46de983b8` and `e26492d` respectively, with unrelated work in
MolSysMT. Use the exact received input digests to qualify a replay.
Each process used one CPU, one worker, one numerical thread and a
4 GiB address-space limit.
The CPU limit was 120 s, increased to 180 s for the displaced lattice.
Each process verifies the reference once and runs Python before Rust.
These single passes include varying system load and warm caches.

| System | Reference (s) | Process (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: |
| Tube | 7.675 | 26.12 | 319392 |
| Groove | 7.688 | 34.79 | 320544 |
| Regular | 1.776 | 13.34 | 292568 |
| Displaced | 10.039 | 69.71 | 325764 |

The first grouped check reached its 135 s wall limit. Three smaller
serial groups passed 26, 34 and 32 tests with `--noconftest` on the
source checkout. They cover all five `test_wet_*_baseline.py` files,
the original public audit, reporting and comparative registers.
The four HTML downloads match the sources and the saved walk example
replays. Full-suite, installed artifact and platform evidence remain
with the regular validation checkpoint.

### The four-window center across probe radii

**16 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37),
[#179](https://git.uibcdf.org/MolI/topomt/issues/179) and
[#194](https://git.uibcdf.org/MolI/topomt/issues/194).** The
[study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window.md#which-void-contains-the-center-after-the-windows-close)
follows the origin and all connected regions through three probes on
each geometry. The [runner](../../devtools/benchlab/wet_window_baseline.py)
reconstructs each complete power-cell proof and compares its digest,
model, component incidence and five landmarks with the
[archived reference](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window_reference_v1.json.gz).
The center-hull check uses a box. All its corners are atomic centers
and every center is inside. Verify that condition, all 108 original
IDs, coordinates, radii, probe and explicit policies on every run.

| Geometry | Radius (Å) | Finite regions / openings | Local witnesses / hull patch witnesses | Owner of origin | Earlier component containing each new region |
| --- | ---: | --- | --- | --- | --- |
| Straight | 0.9375 | 1 / 4 | 57 / 8 | `CHA-1` | First probe |
| Straight | 1.328125 | 8 / 0 | 46 / 0 | `VOI-1` | All eight came from `CHA-1` |
| Straight | 1.40625 | 8 / 0 | 46 / 0 | `VOI-1` | One descendant in each previous void |
| Offset | 0.9375 | 3 / 4 | 64 / 8 | `CHA-1` | First probe. Two additional voids each have one witness. |
| Offset | 1.328125 | 9 / 0 | 45 / 0 | `VOI-1` | All nine came from `CHA-1`. Both smaller-probe voids lost fit. |
| Offset | 1.40625 | 7 / 0 | 41 / 0 | `VOI-1` | Earlier `VOI-7` and `VOI-8` lost fit. Earlier `VOI-9` contains the new `VOI-7`. |

**Inclusion.** Strictly increasing probe radius on a fixed domain and
fixed atomic balls gives nested free sets. Each connected subset at
the larger radius lies in exactly one earlier component. Locate a
certified representative of each new component in the previous checked
model. Store this map in `reference.inclusion`. Separately reconcile all
public regions and patches against the checked witnesses. Only then
join the two maps in `from_previous`, keyed by the new feature ID.
The relation is between different queries. It adds no public parent,
feature or persistent ID. These controls leave the [open chamber boundary](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window.md#follow-the-four-mouth-component)
and the exact critical radii outside their scope.

**Passage.** The [walk check](../../devtools/benchlab/wet_passage.py)
reconstructs each seam from both incident patches and counts it once.
Both channels have eight absorbing patches. All 228 straight and 248
offset region–mouth pairs pass the Y distance and probability checks.
The [tests](../../tests/test_wet_window_baseline.py) remove half a seam,
corrupt assignments, change the probe and reject inclusion in reverse
order or across different obstacles. Closed cases have no applicable
mouth profile.

**Coverage.** Incidence and public transfer pass on 9/9 molecular and
6/6 adapter profiles. The equal-geometry means are 100% over five
molecular systems and 100% over two adapter geometries in one study unit.
Six profiles remain pending (15/21 checked). Independent morphology is
pending for 14 observed nonempty profiles. The empty tetrahedron has no
shape to assess. The two research counters are unchanged.

**Replay.** Use fresh paths in `T`. Each run builds three independent
references and uses each one to check both source backends sequentially.
They agreed on all six records. The earlier twelve-profile regression
retains its own policies. The [straight archive](../../docs/content/benchlab/synthetic/chamber_with_four_windows/wet_straight_windows_v1.json.gz)
has SHA-256 `957ba4991d49db1e68c7cdee0924045f4015dfd452400bb8abfce66716e0434d`
and the [offset archive](../../docs/content/benchlab/synthetic/chamber_with_four_windows/wet_offset_windows_v1.json.gz)
has SHA-256 `f51b5531c090dce598389b3e922da17dfac74c403652c3559ab7a18d31f535d5`.

```bash
python -m devtools.benchlab.wet_window_baseline straight --backend python --backend rust "$T/straight.json.gz"
python -m devtools.benchlab.wet_window_baseline offset --backend python --backend rust "$T/offset.json.gz"
python -m pytest --receptor=llm tests/test_wet_window_baseline.py tests/test_public_projection_audit.py tests/test_offset_window.py tests/test_wet_y_baseline.py tests/test_channel_mouth_profile.py
```

One CPU, 4 GiB address-space limit and 180 CPU seconds per replay,
same software as the earlier panels. Times sum three probes in seconds.
Reference and inclusion took 41.678 s for straight and 50.531 s for
offset. Whole processes including both backends used 47.69 s and
182232 KiB peak RSS, then 58.22 s and 176784 KiB respectively.

| Geometry | Backend | Query | Substrate | Decomposition | Adapter | Reading | Witness checks | Landmarks and passage |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Straight | Python | 0.839 | 0.279 | 0.542 | 0.018 | 0.027 | 1.435 | 0.003 |
| Straight | Rust | 0.672 | 0.239 | 0.417 | 0.016 | 0.025 | 1.445 | 0.003 |
| Offset | Python | 1.041 | 0.365 | 0.654 | 0.022 | 0.036 | 1.924 | 0.004 |
| Offset | Rust | 0.845 | 0.316 | 0.507 | 0.023 | 0.039 | 1.954 | 0.004 |

### Three physical ends among nine mouths

**16 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
and [#194](https://git.uibcdf.org/MolI/topomt/issues/194).** The
[Y study](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#which-three-mouths-belong-to-the-channel)
connects physical ends to the public mouth IDs. Use the axes and
reference points to identify an end across these queries. `MOU-1`
belongs to a pocket at 1.4 Å and to the east end at 2.4 Å.

| Probe (Å) | Finite components / hull openings | Local witnesses / hull patch witnesses | Channel regions / absorbing patches | East, west, north mouth IDs | Region–mouth pairs |
| ---: | --- | --- | --- | --- | ---: |
| 1.4 | 7 / 9 | 145 / 27 | 112 / 8 | `MOU-7`, `MOU-8`, `MOU-9` | 336 |
| 2.4 | 1 / 3 | 85 / 4 | 85 / 4 | `MOU-1`, `MOU-2`, `MOU-3` | 255 |

The [runner](../../devtools/benchlab/wet_y_baseline.py) binds the 88-atom
catalog PDB, frame zero, atomic radii and probe to each original
[reference](../../docs/content/benchlab/synthetic/branched_tube_y/reference_v1.json).
It verifies both complete certificates before their respective queries.
It checks the three straight segments from the origin, finds the exact
boundary component containing each hull witness and follows it to the
public parent and child. Six single-opening pockets keep their own
mouths at 1.4 Å. No pocket survives at 2.4 Å.

The [reader](../../devtools/benchlab/wet_readback.py) requests the mouth
profile by channel feature ID before inspecting the graph. Check each
reported distance against zero at incident regions and one plus the
minimum neighbor distance elsewhere. Compare first-exit probabilities
with the [dense walk](../../devtools/benchlab/junction_walk.py) within
absolute error `1e-11`. The walk also propagates the exit distribution
until the surviving probability is below `1e-12`. This check conditions
on the original graph with equal weights per free crossing. It gives no
physical rate or junction location. The [tests](../../tests/test_wet_y_baseline.py)
alter arm labels, physical patches, mouth IDs, carriers, distances
and probabilities, including an error that preserves the sum.

**Coverage.** Center incidence and public transfer pass on 9/9 observed
profiles (5/5 systems, within-system mean 100%). This covers 9/21 of
the planned profiles, with 12 pending. Passage fields pass on both Y
profiles. The six earlier nonempty profiles and both Y profiles still
need independent morphology checks. The no-fit case is inapplicable.
The [empty-list ambiguity](#two-shells-and-a-reporting-filter) remains.
Neither research counter changes.

**Replay.** The [archived results](../../docs/content/benchlab/synthetic/artifacts/wet_y_baseline_v1.json.gz)
have SHA-256 `59da2cfd6f696c2461ac0b4e7a94c3a8794488487ba7f5885e97d868541e29f1`.
Both backends reproduced identical bytes twice locally. Use a fresh
scratch directory `T`. The tests replay the public and graph checks
without the shared files. Use the commands below for independent geometry
verification. Omitting `--certificates` requests fresh proof construction,
which was outside this run.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab/catalog-topology-2026-12-05/branched_tube_y
python -m devtools.benchlab.wet_y_baseline --certificates "$D" --backend python "$T/y-python.json.gz"
python -m devtools.benchlab.wet_y_baseline --certificates "$D" --backend rust "$T/y-rust.json.gz"
cmp "$T/y-python.json.gz" "$T/y-rust.json.gz"
python -m pytest --receptor=llm tests/test_wet_y_baseline.py tests/test_channel_mouth_profile.py
```

Single-worker replays with the versions and limits recorded for the
first five profiles. Times in seconds sum the two probes on the last
pass. Channel checks include the boundary assignment and the second walk.

| Backend | Reference | Query | Substrate | Decomposition | Dispatch and registration | Public reading | Witness checks | Channel checks | Process | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Python | 8.576 | 2.632 | 0.288 | 2.226 | 0.118 | 0.034 | 12.230 | 1.724 | 27.49 | 304128 |
| Rust | 8.718 | 1.531 | 0.273 | 1.146 | 0.112 | 0.033 | 12.622 | 1.842 | 27.02 | 301744 |

### Two shells and a reporting filter

**16 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
and [#194](https://git.uibcdf.org/MolI/topomt/issues/194).** At 1.4 Å
the [closed shell](../../docs/content/benchlab/synthetic/closed_shell/index.md)
has one enclosed region. The [open shell](../../docs/content/benchlab/synthetic/shell_with_opening/index.md)
has one region with one exit. The independent checker located all 15 and
22 local witnesses respectively, plus the single free hull patch of
the open shell. The public reader recovered `VOI-1` with undefined
exterior depth and `POC-1` with a maximum of eight crossings and
reciprocal links to `MOU-1`.

**Original registry observation.** Setting `min_size=1000` on the open shell
hides both findings. The native component key, 22 carrier tetrahedra,
local regions, opening, result key and witness assignments survive.
The extra Python check at 22 and 23 confirms the inclusive cutoff and
compares the carrier of each local region against the public depth profile.
An empty `to_records()` gives the same observation for the tetrahedron
at 1.7 Å, where the independent reference verifies absence of fit.
Retain the requested filter and the suppression reason in the
[#37 context review](wet_feature_delivery.md#save-three-records-before-comparing-them).
The [BenchLab example](../../docs/content/benchlab/synthetic/wet_feature_baseline.md#does-an-empty-registry-mean-the-probe-cannot-fit)
now explains how the [volume balance](center_volume_balance.md) reads
the retained support and suppression reason directly on a live result.
An exported list of registry rows alone still lacks this information.

| Check through the two shells | Observed profiles | Systems | Pending or unavailable |
| --- | ---: | ---: | --- |
| Center incidence and ownership | 7/7 pass | 4/4 | 14 pending. The filter repeat adds no profile. |
| Public transfer of reported assignments | 7/7 pass | 4/4 | 14 pending. The filtered repeat also passes. |
| Reason for an empty list from registry rows alone | 0/2 | 0/2 | Unavailable in both the filtered and the no-fit controls. |
| Independent morphology | 0/6 | 0/4 | Six pending in the observed set. No fit is inapplicable. |

The within-system mean is 100% for each of the first two checks among
the four observed systems. Keep pending cases in the full panel denominator
(7 of 21 checked). These results leave both research counters unchanged.

**Reference and replay.** The [runner](../../devtools/benchlab/wet_shell_baseline.py)
loads the topology of the 72-atom parent, replaces the rounded PDB
positions with the archived coordinates and retains the parent IDs
0–71 or 6–71. The carbon radius on the molecular path is 0.17 nm.
The earlier ball input used 0.16999999999999998 nm. Uniform radii
cancel from the power bisectors. Use only support planes, vertices and
edges from the archived cells as proposals (closed profile 2 and open
profile 0). Recompute clearance, edges available to the center and
partitions. Verify the complete certificate on each received model
before running DFND. The [tests](../../tests/test_wet_shell_baseline.py)
also reject invalid support and invalid suppression keys.

The [two observations and filtered repeat](../../docs/content/benchlab/synthetic/artifacts/wet_shell_baseline_v1.json.gz)
retain source, model and certificate hashes. Both backends produced
SHA-256 `3a6a3809221821ef1cfec28da831f3fb7a4fed76d1d7878f74d835f551f88a3d`
in the environment recorded below. Compare decoded JSON across gzip
implementations. Use a fresh scratch directory `T`.

```bash
python -m devtools.benchlab.wet_shell_baseline --backend python "$T/shell-python.json.gz"
python -m devtools.benchlab.wet_shell_baseline --backend rust "$T/shell-rust.json.gz"
cmp "$T/shell-python.json.gz" "$T/shell-rust.json.gz"
python -m pytest --receptor=llm tests/test_wet_shell_baseline.py
```

Single passes with the same versions and limits as the five-profile
run below. Times sum two references and three queries in seconds.
The open shell reuses its reference for the reporting filter.

| Backend | Reference | Query | Substrate | Decomposition | Dispatch and registration | Public reading | Witness checks | Process | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Python | 30.499 | 1.673 | 0.285 | 1.256 | 0.131 | 0.004 | 2.698 | 37.49 | 287596 |
| Rust | 29.802 | 0.915 | 0.261 | 0.528 | 0.126 | 0.004 | 2.714 | 35.97 | 290164 |

### Five molecular profiles

**16 December 2026 · [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
and [#194](https://git.uibcdf.org/MolI/topomt/issues/194).** Protocol
`45127ab` froze the [five inputs and failure controls](wet_feature_delivery.md#first-delivery-and-failure-controls).
The [BenchLab example](../../docs/content/benchlab/synthetic/wet_feature_baseline.md)
shows why two pockets on identical atom sets need their own region and
opening records. The [reader](../../devtools/benchlab/wet_readback.py)
uses only the registry and its public operations. The [runner](../../devtools/benchlab/wet_feature_baseline.py)
checks a separate power-cell certificate for each received molecular
model. It verifies native witnesses, partitions and incidence, then
checks the detached public observations against native records.

| Check | Applicable profiles in this subset | Systems | Scope |
| --- | ---: | ---: | --- |
| Center connectivity and opening ownership | 5/5 | 2/2 | 12 local-region witnesses and 24 hull-patch witnesses. Includes verified absence of fit. |
| Unfiltered public transfer | 5/5 | 2/2 | Families as reported, component identities, source atoms, local regions, openings and reciprocal mouth links. |
| Independent morphological interpretation | 0/4 | 0/2 | Pending for four nonempty profiles. No feature to interpret at 1.7 Å. |

Center volume, wall area, atom roles beyond support, body reach,
arbitrary nested features and
performance qualification remain outside the five checks. Neither
research counter changes.

**Unit control.** The reference receives the requested quantity through
the active standard unit and explicitly extracts nm, independently of
DFND. In this environment a direct conversion of 1.4 Å gives
0.13999999999999999 nm. Going through 140 pm gives 0.14 nm. The 1.7 Å
case also changes by one binary64 step. In these three profiles both
the model digest and result key change. Python and Rust also agree on
the pm repeat against its own exact inputs. It retains the same physical
incidence, public supports and links. The pm model digests start with
`2f1bc1b62c6f` (tetrahedron 1.4 Å), `f995e87f63e4` (tetrahedron 1.7 Å)
and `1faf87116af4` (gates 1.4 Å). Keep the requested and received
radii in the #37 context review, especially at a strict threshold.

**Replay.** Use a fresh output path in task scratch for each run.
Both backends reproduced the [same JSON](../../docs/content/benchlab/synthetic/artifacts/wet_feature_baseline_v1.json)
with SHA-256 `328d693f39e37fbec28d96c472a7a11557836baa15730375713f3c4e7f0e6927`.
The [negative controls](../../tests/test_wet_feature_baseline.py) exchange
owners without changing counts, break links, alter support and reject
a mismatched model. The runner stops on a failed incidence or transfer
check and saves the partial record. Inspect the first failed profile
before changing DFND or the catalogue.

```bash
python -m devtools.benchlab.wet_feature_baseline --backend python "$T/python.json"
python -m devtools.benchlab.wet_feature_baseline --backend rust "$T/rust.json"
cmp "$T/python.json" "$T/rust.json"
python -m pytest --receptor=llm tests/test_wet_feature_baseline.py
```

Single passes on Ixtlilton, Xeon E5-2630 v4, one CPU, one worker and
one numerical thread, 4 GiB address-space limit and 120 CPU seconds
per process. Python 3.14.10, MolSysMT `be9aadc06`, PyUnitWizard
`4b68ca4`, NumPy 2.5.5 and SciPy 1.18.1. The temporary Rust companion
used the locked offline release build in the [documentation checkpoint](documentation_checkpoint.md).
Each time below sums five calls in seconds. The query includes
substrate preparation, decomposition and dispatch with registration.
The process total also includes startup and model comparisons.

| Backend | Reference | Query | Substrate | Decomposition | Dispatch and registration | Public reading | Witness checks | Process | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Python | 1.315 | 0.555 | 0.328 | 0.072 | 0.154 | 0.006 | 0.110 | 3.62 | 274488 |
| Rust | 1.337 | 0.544 | 0.322 | 0.065 | 0.158 | 0.006 | 0.105 | 3.73 | 275056 |

### Previous strict geometry checks

**Strict DFND, 2026-12-15.** Start with the [three descriptions and
remaining checks](strict_contact_contract.md). The explicit
`shared_faces` + `positive_area` policy now records geometric banks,
shores and separate wet and hull depths. Other policies keep their
earlier semantics. The [local reach study](shore_reach_bounds.md)
settles the five-atom threshold and split ownership on a common face.
For 280 incident pairs across the four groove and tube queries it finds
130 strict placements and 150 certified gaps. Grouping those local
regions by incident parent gives 129 reached polygons. The
[component study](component_shore_reach.md) finds 22 more from other
carriers. The [sweep study](swept_union.md) verifies overlap on all
127 polygons reached from both sources, resolving the previous 20
open cases. It bounds the union on one polygon and dry cell in each
system. [Refining the sweep](sweep_refinement.md) now checks the source
and target budgets against known measures and sums over every dry
cell once per finite parent on three small hulls. One dry cell reached
by the probe has no shore. Keep the volume conditional on the mesh.
The [limiting contact study](limiting_contacts.md) now separates
absence, isolated contact, curves and patches. In separated gates at
1.4 Å both pockets list the six carrier atoms. Four atoms can be touched
per pocket, with two in common. The opposite dry tip can also contribute
a wall from outside the wet mesh. Review these atom roles with the
maintainer before changing public semantics. The [wall sections](wall_sections.md)
now recover each atom's area, band openings and center volume on two
grids for all four groove and tube queries. The middle of the groove
has more wall and more open area than the tube at 1.4 Å. At 2.2 Å an
end band of the open groove has free positions but zero free hull.
Keep lateral escape as a separate test.

The [dry volume pilot](sweep_precision.md) now bounds the swept
fraction inside an undecided tetrahedron with two affine cuts. At
source depth 2 and target depth 12 the two positive controls meet
all three width criteria. The two deep controls give exact zero.
The [complete dry sweep](passage_sweep.md) now meets the aggregate
budget on all 704 groove and 402 tube cells. All signs are resolved.
Of 100 reached dry cells, 38 have no shore. Of 95 shore carriers,
33 receive zero. A shore alone cannot decide reach. These volumes
depend on the selected mesh.
Keep confinement and public promotion under review in
[#180](https://git.uibcdf.org/MolI/topomt/issues/180). Finish each
stage with the derivation, decision, counterexamples and public scope
in the contract and method book.

**Provider update, 2026-12-16.** TetraRex is now **T-Rux**.
Use [MolI/trux](https://git.uibcdf.org/MolI/trux/issues) for provider
issues. Historical runs keep their original names and imports.

**Provider direction, 2026-12-20.** Develop T-Rux as the future
triangulator, with SciPy/Qhull as the production route and DFND
reference during the experimental phase. Run opt-in comparisons and
report findings to T-Rux. The [receiving review](trux_receiving_contract.md#working-direction)
records the API, three SciPy reference cases and two specialist requests.

**Opt-in T-Rux receiver, 2026-12-21.** The [2PK4 replay](trux_opt_in_2pk4_2026_12_21.md)
qualifies the experimental mesh configuration against SciPy in the shared
editable environment. Both paths reproduce the wet and dry graphs,
original openings and public result for the archived frame. Complete-query
timings overlap. Retain Qhull as the operational reference and keep
provider-specific location and face labels as separate receiving studies.

**Strict spatial clipping, 2026-12-21.** The
[native replay](indexed_spatial_clipping_2026_12_21.md) keeps vertex IDs
across the successive planes of a spatial power cell. Raw wet, dry and
public fingerprints match on 1CRN and 2LYZ. Median strict query latency
fell by about 4% on both pinned SciPy meshes with one worker.

**Strict planar clipping, 2026-12-21.** The
[triangle projection replay](shared_planar_projections_2026_12_21.md)
shares reconstructed vertices between power cells of the same triangle.
The 2LYZ triangle replay saves 31% of construction time. On a prepared
mesh, strict query and public projection take 8% less time in 2LYZ and
14% less in 1CRN. The complete wet, dry and public fingerprints agree.

**Mesh identity, 2026-12-15.** The [first TetraRex review](tetrarex_mesh_review.md)
found 68 matching tetrahedron inventories and nine explicit ties.
The [second snapshot](tetrarex_symbolic_replay.md) resolved all 77
with an explicit symbolic order. Wet component, opening and public
feature counts agree on nine selected profiles. Dry banks change.
The provider has published both source revisions internally. The current
[experimental pathway](trux_receiving_contract.md#working-direction)
applies to subsequent runs.
The [two provider proposals](mesh_sections.md#decisions-and-ownership)
cover incident cell location and the final subdivision of tied cells.
Adoption still needs provenance, a failure policy and a measured
graph-level benefit.
The [edge lookup correction](../archive/dfnd_edge_identity.md)
preserves the first-appearance IDs. Reconstruct historical edge records
before interpreting atom selections, lengths or incidence.

**Fixed physical targets, 2026-12-15.** The [mesh study](mesh_sections.md)
matches the groove stations, openings and all 338 wall approaches on two
meshes. At 2.2 Å the union of SciPy wet vertices misses 22 of 40 atoms
with positive wall area, accounting for 23.83% of that area. Both
SciPy lattices at 0.4 Å recover all 49 openings and all 61 wall atoms.
The alternative regular lattice passed the station checks. Its area
integration stopped at an unresolved strip. The displaced lattice used
SciPy only.

**Planar replay, 2026-12-15.** The [strip integration check](lattice_opening_bands.md)
reproduced the width failure at the exact −4.5 Å cut on two triangles.
The developer integrator now proves the absence of disk overlap before
measuring an entirely free triangle directly. Both diagonals of every
cyclic quadrilateral preserve all 49 aperture profiles. Keep the old
incomplete provider run separate. No new T-Rux execution is needed.

**Window interiors, 2026-12-15.** At 0.4 Å the [four central windows
per grid](lattice_exposure.md#short-entrances-and-a-broad-interior)
in both lattices have enclosed entrance stretches longer than one
probe diameter. Neighboring paths connect farther inside. A cut
specific to this radius certifies direct escape over the positive
octant from more than 73% of the free volume. Keep the earlier
common cut when comparing radii.

**Fixed end windows, 2026-12-15.** The [square passage](square_window_passage.md)
and [BenchLab unit](../../docs/content/benchlab/synthetic/square_window_passage/index.md)
cover nine variants. Both strict backends match the validator on all 29
openings. Two locally split cells each have three verified regions.
The first added layer changes the public family. The fourth blocks
sideways escape at the midpoint. Only the seventh closes the sides.

**Route enclosure, 2026-12-16.** The [straight route study](route_enclosure.md)
recovers the axial profiles on all nine prisms and two new controls
without a supplied axis. Both strict backends match all 36 openings.
The two-gap control retains a 4.798 Å interior bridge. Four blocked
normal directions leave 1 Å unresolved until diagonal paths prove escape.
These are developer controls within #180. The stage counts are unchanged.

**Bent route, 2026-12-16.** In the [U-shaped control](u_sections.md)
all 34 stations on 20 cuts match the geometric predictions. At 6 Å
both arms can reach the new side window at the same height. At 7.5 Å
only the right arm can. The two beveled turns in each model exclude
the opposite mouth despite its presence in the same plane.

**Recovered bend, 2026-12-16.** In the [120° tube](bend_sections.md)
all 30 extra pieces on 26 interior planes lead to the separate pocket
mouth. None of the 30 interior cuts gives the channel station an exit.
Near the last mouth, 11 of 32 positions change intersection when the
secant span doubles. At the one discordant pair selected for a full
check, 0.28938 Å from the end, in-plane access also changes. Both
constructions agree. The 3D channel retains its two mouths.

**Tilted U sections, 2026-12-16.** All [44 trials on 28 planes](u_tilt.md)
agree with independent full-width barriers or free paths. At 5.5 Å
on the left, a horizontal cut and both routine secants miss the
window. Tilts between 1.775° and 7.100° (rounded) reach it. At 6 Å
the horizontal cut gives access from both arms and both secants
block it. The two upper mouths remain terminals of the chosen path.

**Confinement review, 2026-12-16.** All 24 [departure bounds](u_departure.md)
agree with the independent geometric predictions. Eight thresholds
are unattained. The [direct escape trial](confinement_and_percolation_review.md)
checks 243 positions on 16 inputs. Lateral rays recover all 135
sampled prism sections but miss a tilted window in the U. A ray
through a nominal lattice center can miss a free path less than
0.12 Å away. Preserve these failures and keep routine DFND unchanged.

**Transverse rays, 2026-12-16.** In [87 trials on four routes](route_escape.md)
the four rays find 37 of 46 station and opening pairs. Projecting patch
witnesses adds none. A short turn recovers eight further side accesses.
The remaining miss is a terminal visible along an unsampled line.
The effect of the turn was measured after seeing the misses.

**Wall fraction and orientation, 2026-12-16.** The [paired prisms](boundary_projection.md)
have identical projected areas in every direction. At 0.4 Å the
wall covers 51.98% of each boundary. The central 3 Å give 99.95% and
2.01%. Keep the position and both areas. From the tube centroid two
verified escape cones fall between all sampled directions on both
grids. The new [notebook](../../docs/content/benchlab/synthetic/square_window_passage/inspect_boundaries.ipynb)
compares fixed and moving origins. See the hierarchy decision below.

**Opening support and probe scale, 2026-12-16.** The [five route controls](section_openings.md)
keep all 60 verified accesses after rejecting 274 of 348 pairs. One
target and an optional turn find all 60 on these cuts. The offset fork
places 14 other intersections behind a wall. The [eight-sphere cube](angular_access.md)
keeps six exits up to strict closure even as the visible fraction shrinks
to zero. Balanced directions can hide narrow windows.

**Oblique passage, 2026-12-16.** The [independent window](oblique_window.md)
agrees with the predicted lengths in planes and 0.50 Å half-width slabs.
Stored patch points find 24 of 30 lateral accesses and all six terminal
controls at about 5% of the strict build cost here. Directed cuts find
the other six in a follow-up. On the fork a second opening remains
disconnected in the slab. The three dry banks retain their orientations
as probe clearance changes.

**Decision under #180, 2026-12-16.** Adopt the
[hierarchy of evidence](taxonomy_architecture_decision.md#passage-and-confinement).
The [27-sphere control](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
passes all five radii. One opening can reach opposite sides and a
`Percolating` can include an obligatory laterally enclosed band. Keep
the existing names, IDs, mouth policy and query costs. The [passage
reader](../../devtools/benchlab/boundary_passage.py) is a BenchLab
operation on a captured strict graph. It does no geometric search.

The [protocol](../../docs/content/benchlab/synthetic/simple_cubic_lattice/protocol.md)
and exact input were fixed in `b62b3b1`. Study `18a1e7c` retains the
checked Python profiles, two notebooks and both backend tests. Rebuild
the five profiles into a fresh file in a disposable directory `T`.

```bash
python -m devtools.benchlab.simple_cubic_lattice "$T/profiles.json.gz"
python -m pytest --receptor=llm tests/test_boundary_passage.py
```

Compare the physical partitions and selected sides across runs. Local
IDs, triangulation and attribution can differ. The original mesh has
48 full-dimensional cells. The checker matches 192 region witnesses
and 144 free hull patch witnesses over five queries per backend. Four
parallel lines per axis give 12 verified crossings at each of the
first three radii. The analytic square cover rules out
a detour at the last two. The central band was derived after the first
crossing run. Tests include contact and neighboring positions on both
sides of the band. This does not qualify a general confinement detector.

**Four alternatives with fixed endpoints, 2026-12-16.**
The [lane protocol](../../docs/content/benchlab/synthetic/simple_cubic_lattice/lanes_protocol.md)
in `ae4a235` precedes the [measurements](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md#could-the-probe-bypass-a-blocked-lane)
in `d453640`. At 1.875 Å every path between the two selected points
must traverse the central band. Each of its four lanes admits a bypass.
The independent slab check finds 4, 4 and 1 connected regions at
thicknesses 3.125, 3.750 and 4.375 Å. Widening the observation region
allows lateral transitions beyond the tangencies. The whole block
retains one `Percolating` with 24 physical openings throughout this
fixed-probe experiment.

Rebuild with a fresh output in `T`. The [study](../../devtools/benchlab/lattice_lanes.py)
uses the Python strict DFN and [box partition](../../devtools/benchlab/corridor_bins.py).
The [tests](../../tests/test_lattice_lanes.py) pin the saved bytes and replay
the geometric results, allowing local graph IDs and attribution to vary.

```bash
python -m devtools.benchlab.lattice_lanes "$T/lanes_v1.json.gz"
python -m pytest --receptor=llm tests/test_lattice_lanes.py
```

One complete archive took 10.48 s and 167184 KiB peak RSS on one CPU.
This includes verification, three slab checks and two refinements.
The experiment adds no work to ordinary DFND calls. The 60 selected
tests covered lanes, passage, wall sections, paths, the BenchLab reader
and report consistency. Ruff and scoped mypy passed for the three new
Python files. The [route notebook](../../docs/content/benchlab/synthetic/simple_cubic_lattice/lanes.ipynb)
ran separately. Sphinx used its saved output and local extensions from
`topomt-dev` where absent in `MolI_dev@3.14`. The local site check
covered 474 pages and 173090 links. The new route experiment covers
Python only. Leave cross-backend replay with #179 and full-suite,
installation and CI validation with the [normal checkpoint](../forgejo_receiving_2026_11_20.md).

**Bent arm accounting, 2026-12-16.** The [open U follow-up](u_sections.md#disjoint-volumes-and-repeated-visits)
checks two supplied paths of identical geometry with two and three
mouths. Thirteen ordered visits use ten spatial bins. Both upper-arm
volumes agree with the independent validator. About 0.81% of the
side window can be reached from both arms at fixed height. The
entire opening can be reached from either arm in 3D. Access depends
on the permitted motion. The whole parent and its two or three
mouths retain the existing registration policy.

The 82 selected tests cover the U, earlier lanes, wall sections,
paths, boundary passage, the BenchLab reader and report consistency.
Ruff and scoped mypy passed for the four Python files. The executed
[arm notebook](../../docs/content/benchlab/synthetic/open_u_channel/arm_support.ipynb)
and four supporting downloads match the local site at `674cf0f`.
The strict Sphinx build used the same local extension setup as
the lattice. The site check covered 476 pages and 174738 links.
The new study covers Python. Cross-backend replay remains under
#179 and the full suite, installation and CI remain with the
[normal checkpoint](../forgejo_receiving_2026_11_20.md).

**Withheld split height, 2026-12-16.** The [U search](u_sections.md#finding-the-first-connection-from-the-upper-face)
recovers the same 6.08308382 Å limiting height from both pairs of
upper anchors. It selects the points from the top face and uses
neither the prescribed route nor the row thresholds. All 62 midpoint
decisions agree with 3D clipping. The four independent end checks
agree before and after deferring full-domain work. A lower plane
can close again while the slab retains a path above it.

At `b985050` the 71 focused tests cover the new search, both U
studies, departures, oblique windows, readers and report consistency.
Ruff and scoped mypy passed for the four Python files. The executed
[first-connection notebook](../../docs/content/benchlab/synthetic/open_u_channel/first_join.ipynb),
PDB, archive and figure match the local site. Sphinx used the same
extension setup as the preceding study. The site check covered 478
pages and 176392 links. Keep Python-only study scope, #179 and the
[regular checkpoint](../forgejo_receiving_2026_11_20.md) for cross-backend,
full-suite, installation and CI checks.

**Four upper windows, 16 December 2026.** The [joint sweep](../../docs/content/benchlab/synthetic/simple_cubic_lattice/top_sweep.ipynb)
recovers the [predictions frozen at `fe4ed9e`](../../docs/content/benchlab/synthetic/simple_cubic_lattice/sweep_protocol.md)
for the five original probes and one nearby control under #179.
At 1.875 Å the cubic block has four lateral passes, all opening
immediately beyond a depth of 1.875 Å. All six pairs communicate,
although the central vertical line is still blocked. Reducing the
x spacing by 0.078125 Å separates the transitions. The two pairs
at fixed y join first. The four remaining pairs join beyond about
1.92598329 Å. Both models retain one `Percolating` with 24 physical
openings and zero `Mouth` children. The selected top openings
6, 10, 16 and 18 are scoped to their source results.

The [solver](../../devtools/benchlab/face_sweep.py) selects one
anchor per free piece of a rectangular top face and refines only
intervals where the groups can change. It pools positive paths by
transitivity and reuses covered vertical planes. One spatial clip
resolves any undecided pairs at that depth. A depth interval records
all newly connected pairs together. Resolution bounds interval width
only. The coarse sweep hides the second event in the edited block.
Only the independent geometry establishes a tie in the original.
At 1.250 Å the limiting depth is zero and the face remains split.
One or zero anchors yield no event.

Replay `python -m devtools.benchlab.lattice_sweep FRESH.json.gz`
using a fresh scratch path. The [archive](../../docs/content/benchlab/synthetic/simple_cubic_lattice/sweep_v1.json.gz)
retains both widths, original DFND witnesses, validator receipts
and memberships. The [tests](../../tests/test_face_sweep.py) replay
all 112 positive-depth fine partitions with full spatial clipping.
The independent validator checks all ten distinct positive endpoint
slabs and each original hull. Full top-face and clipped-domain
identities are separate. At zero depth use the face proof with the
original openings. No zero-height volume is constructed.

On one idle-priority CPU, three local Python repeats at the fine
width gave median CPU times of 43 and 61 ms for the joint searches
on the cube and its edit. Six independent `FaceJoin` searches on
the same selected anchors took 276 and 236 ms. The corresponding
numbers of partitions were 31 and 53 versus 186 individual trials.
All six depth brackets agree exactly in each model. These timings
include solver construction, excluding import, model loading, native
DFND and validator replay. The complete study took 17.53 s elapsed
with 163748 KiB peak RSS. This small optional study adds no work to
routine detection.

At `804d6ec` the 85 focused tests cover both face searches, the U,
lattice lanes, boundary passage, readers and report consistency.
Ruff and scoped mypy passed on the four changed Python files. The
notebook ran separately with a local kernel. The strict one-worker
Sphinx build used the preceding study's extension setup. Its 480 pages
and 178053 local links passed inspection, including a byte comparison
of the notebook, input, archive and figure. This is a Python BenchLab
check. Leave other backends, the full suite, installation and CI for
the [regular checkpoint](../forgejo_receiving_2026_11_20.md).

**Three cuts of the Y, 16 December 2026.** The [protocol at `9dae21e`](../../docs/content/benchlab/synthetic/branched_tube_y/cut_protocol.md)
compares the complete 31-region band with both thinning orders.
The [notebook](../../docs/content/benchlab/synthetic/branched_tube_y/cut_extent.ipynb)
replays the measurements under #179. Preserve all three candidates.
The smaller graph cuts share 7.55184 Å³ and differ by 0.28102 Å³
of accessible space. Counting nodes ranks their volumes backwards.
The broad cut leaves an additional 0.26951 Å³ disconnected from
all mouths after removal. Each distal anchor stays in its own arm
for all three graph cuts.

| Selected local regions | Cut (Å³) | Full x range (Å) | Full y range (Å) | Full z range (Å) | Center error (Å) | Farthest witness (Å) |
| ---: | ---: | --- | --- | --- | ---: | ---: |
| 7 | 7.71413 | −3.790 to 1.522 | −0.705 to 5.741 | −1.149 to 0.889 | 3.789 | 4.445 |
| 8 | 7.67056 | −3.813 to 1.522 | −0.705 to 5.741 | −1.149 to 0.889 | 3.906 | 4.635 |
| 31 | 29.25540 | −5.835 to 2.330 | −1.025 to 8.607 | −1.299 to 1.287 | 3.093 | 8.111 |

The [extent calculation](../../devtools/benchlab/y_cut_extent.py)
bounds the closure along each axis by intersecting power-cell chords
with the owner's expanded sphere. The table rounds these limits.
All three bounding boxes contain the origin. Only the 31-region
cut includes its owning region. The inferred means are free but all
miss the original 2.5 Å tolerance. All three supports fail the
4 Å witness test. The graph bands around each mean count three arms.
Only the broad cut also passes the independent separation check for
those cubes and keeps the distal anchors in the correct exterior
groups. The 1.4 Å bend retains two arms and a separate pocket.

The [runner](../../devtools/benchlab/y_cut_study.py) samples sections
along the dominant signed axis of each opening relative to the mean.
Each candidate plane must clear the full extent of every non-arm
region and precede every carrier vertex of the original opening.
The independent checker reconstructs 27 distinct sections. Two
successive single-piece sections define a gate at the first sample.
The three gates at each spacing leave one central free part and
three connected outer caps, each reaching its own physical opening.
All six central parts contain the origin and exclude the three distal
anchors. These parts include space outside the graph cuts.

At 1 and 0.5 Å spacing the two thin reconstructions differ by
0.40452 and 0.53748 Å³ respectively. Changing the spacing at fixed
cut changes 1.15992 and 1.02695 Å³ respectively for 7 and 8 regions.
All are symmetric differences on the free volume. For integration
only, enclose each box at 56 dyadic bits and charge the entire excess
box volume as error. Retain widths below 0.000001 Å³. The original
85 witnesses and four hull patch witnesses agree with the checked
partition. No automatic junction assignment or public feature change.

Replay on one CPU with single-threaded numerical libraries and a
fresh scratch destination `$T`. The shared proof is pinned by hash.
Omit the certificate argument to rebuild it. The [archive](../../docs/content/benchlab/synthetic/branched_tube_y/cut_extent_v1.json.gz)
keeps source digests, all paired comparisons and the failed criteria.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
python -m devtools.benchlab.y_cut_study "$T/y.json.gz" --certificate "$D/catalog-topology-2026-12-05/branched_tube_y/2_4/certificate.json"
```

The first attempt reached 195 s. The complete instrumented replay
used 262.66 s elapsed and 326084 KiB peak RSS. Integrating the
ten distinct boxes including the whole hull took about 200 CPU s.
This optional BenchLab analysis adds no cost to normal detection.

At `feaca2c` all 68 focused tests passed, including the original
Y and bend graph replay on both Python and Rust. The first run
skipped the Rust case. For the repeat, Cargo built the companion
offline from the lockfile in scratch with one job. The new study
uses Python. Ruff checked the repository and scoped mypy checked
the three changed Python files. The separately executed notebook
matches the strict single-worker Sphinx build, including the figure,
original graph and download archive. The site check verified 482
pages and 179725 local links. Retain #179 and the [normal checkpoint](../forgejo_receiving_2026_11_20.md)
for full-suite, installed-package and CI evidence.

### Common planes on the Y

**16 December 2026, #179.** [Protocol](../../docs/content/benchlab/synthetic/branched_tube_y/common_planes_protocol.md)
`5b68688` fixes the grid origin at each opening. The
[follow-up](../../docs/content/benchlab/synthetic/branched_tube_y/section_limit_protocol.md)
`8b40f82` follows the first two-piece observations beyond both western
support bounds. The [notebook](../../docs/content/benchlab/synthetic/branched_tube_y/common_planes.ipynb)
and [study](../../devtools/benchlab/y_common_planes.py) at `fe7ca77` keep
both failures. Compare the two thinned cuts at 2.4 Å. The same 85
local witnesses and four hull witnesses check against the independent
partition. Each reconstruction has one connected central part without
original exits and three caps, each assigned its own opening.

| Direction | Limiting non-arm regions for 7 / 8 | Support bounds (Å) | Upper end of first usable bracket (Å) |
| --- | --- | --- | --- |
| East | 59 / 59 | 1.763754 / 1.763754 | 1.763754 |
| West | 27 and 43 / 45 | 3.789943 / 3.812604 | 3.918124 |
| North | 55 / 55 | 5.740670 / 5.740670 | 5.740670 |

Values are rounded. The eastern lower endpoint has two pieces.
The eligible side passes. In the west the two pieces join after
both limits. The fixed transverse separating sheet and direct
connections to a common line were inconclusive. Preserve these
attempts. Bisection supplies a bracket, with width below
1.17 × 10⁻¹⁰ Å. It cannot prove the first transition.

**Additional test after the failed attempts.** The [section checker](../../devtools/benchlab/section_persistence.py)
uses the independently verified power cells. For each height interval
discard edges covered by one ball. Require every remaining clipped
edge to be free and span the entire interval for the chord test. Its
section vertex moves linearly. At any one height, the free polygon
edges of the slice skeleton suffice for connectivity. They occur
among the chords of the moving vertices.

* For the lower exclusion, remove a chord only if one fixed fraction
  along it lies inside the same closed ball at both ends of the
  interval. Convexity blocks every intermediate chord. Even the
  remaining graph is disconnected in both western blocks from the
  smaller competing bound to the lower bracket endpoint.
* For persistence, retain a chord only if its four endpoint positions
  admit a strict separating plane for each expanded ball. Their convex
  hull contains every intervening chord. These links alone connect
  all vertices over both western blocks for 0.5 Å above the bracket.
  East and north use the common-line test. A failed sufficient test
  alone leaves the corresponding interval unresolved.

| Mouth-anchored step | Free volume in either central box (Å³) | Symmetric difference between orders (Å³) |
| --- | ---: | ---: |
| 1 or 0.5 Å | 29.907347 | 0 |
| 0.01 Å | 28.372969 | 0 |
| Upper ends of the three brackets | 28.339444 | 0 |

All boundary layers together contain less than 1.284 × 10⁻⁸ Å³ even
including solid space. The zero differences above refer to identical
chosen boxes. The limiting locations are bounded. The known origin is
inside and all distal anchors outside. All three original trial centers
still fail at 2.5 Å. The 1.4 Å bend retains two arms and its separate
pocket. End this spacing experiment here. For further localization
reserve a displaced unequal-arm Y and a matched bend. Withhold their
axes and center before choosing a selector.

Reuse the shared certificate above with a fresh private `T`.

```bash
D=/fast_data_2/MolI/topomt/local_data/benchlab
python -m devtools.benchlab.y_common_planes "$T/planes.json.gz" --certificate "$D/catalog-topology-2026-12-05/branched_tube_y/2_4/certificate.json"
```

On one idle-priority CPU the study used 88.22 s elapsed and 324344 KiB
peak RSS. A test run including certificate generation reached the 148 s
budget. Keep full certificate replay in the study. Routine tests use
small exact controls and rebuild the limiting Y caps. The focused
geometry and public panel passed 106 tests. The contact, reader and
governance run passed 67, with overlap. Ruff and scoped mypy passed.
The notebook ran separately. Single-worker Sphinx passed with missing
documentation extensions exposed temporarily from `topomt-dev`.
No DFND runtime, defaults, registration or atom selection changed.
Keep #179 and #180 open. Full-suite, Rust replay for this follow-up,
installed-package and CI evidence follow the [normal checkpoint](../forgejo_receiving_2026_11_20.md).

**Earlier contact review, 2026-12-15.** See
[wet and dry contacts, coast and probe reach](dry_contacts_and_probe_reach.md)
under [#180](https://git.uibcdf.org/MolI/topomt/issues/180).
The five-atom control separates centre passage from body reach.
In the groove, a flat row can appear as a resident target in dry
interfaces. [Contact and depth controls](dry_contacts_and_probe_reach.md#which-measurements-depend-on-the-flat-neighbor)
now separate starting cells from links. Both tube depth maps are
unchanged. In the groove 227 and 248 dry depths differ at the two
radii. In [separated gates](dry_contacts_and_probe_reach.md#an-open-face-can-be-unavailable-to-one-parent),
each parent misses two gates owned by the other. The [split pyramid
control](dry_contacts_and_probe_reach.md#split-regions-on-a-subdivided-face)
keeps four exits paired across two tilings. These checks support the
explicit geometric policy above.

**Dry contacts and lateral confinement, 2026-12-15.**
[BenchLab](../../docs/content/benchlab/synthetic/surface_groove/passage_banks.md)
and [replay record](passage_banks.md). At both groove radii the same
dry nodes form nine components by face and one by edge. Adding only
positive-area contacts across mismatched triangles already connects
all nine. The original graphs remain available. In the tube
at 1.4 Å, six blocked chords admit detours within 11 Å of lateral
enclosure. In the groove at 1.4 Å an upward exit at least 2 Å wide
spans the same length. After the contact review assign disjoint
volumes and actual wall patches to intervals of a supplied route
in spatial step 4.
Count contact on the local wet region before extending beyond
single-parent systems.

**Dry support, 2026-12-15, [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [dry comparison](dry_banks.md) and [BenchLab reader](../../docs/content/benchlab/synthetic/pathological_jittered_cube/dry_banks.md)
check 261 fully dry tetrahedron occurrences. The four queries each
have one physical excluded set and one wet component. The dry graph
has zero to three banks. At 0.4 Å the two displaced banks come from
collinear sites and account for 0.00587% of the excluded volume.

**Decision for [Forgejo #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [paired measurements and alternatives](../pending_proposals/dfnd_channel_wall_evidence.md#paired-lattice-decision)
inform the agreed reading. Keep both sets of physical
openings accessible regardless of family, record the direct exposure
and require local support for any claim of an enclosed passage.
The current families and child counts remain in force. Retain
[spatial step 4](spatial_characterization_itinerary.md#4-follow-a-corridor)
for disjoint volume and wall support under [#179](https://git.uibcdf.org/MolI/topomt/issues/179).
Both Y cuts and automatic chamber boundaries stay open. Stop for
discussion before changing the classification or resolving a physical conflict.

**Paired lattices, 2026-12-14.** [Reader and notebook](../../docs/content/benchlab/synthetic/pathological_jittered_cube/lattice_exposure.md)
and [replay record](lattice_exposure.md). At 0.4 Å the shared opening
accounts for 97.63% and 97.30% of the free hull area. The 48 smaller
windows match by side and square across the two lattices.
Every direction in the positive octant allows escape from a verified
subvolume (40.79% and 41.25% of free volume). At 1.4 Å only the
shared opening survives on both. These are finite, fixed geometries.
The regular hull has an additional oblique face. Use the seven sectors
in the protocol to compare its area with that of the 54-plane hull.

**Shape, openings and walls, 2026-12-14.** [Study, code and checks](opening_shape.md)
and [reader](../../docs/content/benchlab/synthetic/surface_groove/opening_shape.md).
At 1.4 Å the well and groove have elongations of 1.03 and 4.72.
The tube reaches 32.08. The groove and tube have similar longitudinal
spreads but differ in where the probe can leave. Both grid offsets
and secondary probes preserve the open middle versus the terminal
exits. The larger well remnant at 2.2 Å has a blocked centroid.
Retain the original interior witness and both separate parents.
Only the supplied axes and whole-component wall areas were tested.
No public labels or plan counts changed.

**Single-opening review, 2026-12-14.** [Measurements and notebook](../../docs/content/benchlab/synthetic/blind_well_d6_r6/escape.md)
and [remaining decisions](feature_depth_and_sections.md#continue-beyond-channels).
An interior station in each system has one of six direct exits at
1.4 Å. The shell can later trap the probe. The well can split while
both parts remain open. A whole-hull bound excludes trapping from
1.4 Å upwards in both the well and groove. The strict parents and
mouths agree across Python and Rust. No promotion or stage count changed.

**Feature depth and section roles, 2026-12-14.**
The [public query](../../docs/content/user/reading_topography.md#how-deep-is-a-pocket-and-what-if-there-is-no-exit)
distinguishes open, percolating and enclosed results with original
opening support. The [four profiles](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/section_roles.md)
locate the outlet and the effect of a distal edit. A sampled minimum
alone cannot establish a chamber window. [Replay and remaining work](feature_depth_and_sections.md).
Neither plan has passed a new full stage.

**Connected apertures, 2026-12-14.**
The [four-ring controls and bend](../../docs/content/benchlab/synthetic/two_chamber_tube/apertures.md)
agree with the tested independent checks. Of 30 bend cuts, 26 have
extra free patches. The smallest sampled area moves with the tangent
scale while the smallest centered radius stays at the midpoint.
The [measurement record](transverse_apertures.md) distinguishes
plane geometry from three-dimensional capacity. Both counts stand.

**Winding inside a void, 2026-12-14.**
The [toroidal study](../../docs/content/benchlab/synthetic/toroidal_void/circuit.md)
recovers the circuit at 0.53 Å and excludes winding at 1.4 Å for the
specified axis. At consecutive binary64 radii bracketing 1.02905858 Å,
Python and Rust return one void on both sides. One patch closes and
winding disappears. The [proof and two graph tests](toroidal_circuit.md)
separate ordinary cycles, winding and physical paths. Multiple routes
can describe one feature. Both progress counts remain unchanged.

**Two paths through the helix, 2026-12-14.**
[BenchLab](../../docs/content/benchlab/synthetic/helical_tube/routes.md)
checks a 31.7383 Å interior shortcut at 1.4 Å and an 83.7941 Å
widest passage at both probes. The [clipped cell check](helical_corridor.md)
establishes a limiting radius of 2.365489 Å. The Python strict DFN
agrees with the reference, including the separate pocket and void at
2.2 Å. Both displayed routes have the same two ends. Keep the choice
of route objective separate from feature identity.

**Automatic endpoints and an interior bound, 2026-12-14.**
[BenchLab](../../docs/content/benchlab/synthetic/two_chamber_tube/opening_points.md)
recovers the four-ring centers and an automatic 2.88658 Å bend
route. A separating cut and a second route establish a 2.93295 Å
limit for the complete pair of opening supports. The [replay and
viewer notes](automatic_corridor.md) distinguish these checked paths
from the supplied Y arms and the current drawing skeleton. Both plan
counts and public behavior remain unchanged.

**Transverse centering, 2026-12-14.** [BenchLab](../../docs/content/benchlab/synthetic/two_chamber_tube/centering.md)
and the [numerical record](transverse_centering.md) give a fixed-end
limit of 2.88645 Å in the bend. An independent check covers all
2,304 atom–segment pairs. With the original automatic end witnesses,
the exit still limits the probe to 1.76424 Å. Keep that control.
The result leaves both delivery counts unchanged.

**Checked paths, 2026-12-14.** [BenchLab](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_path.md)
recovers the exact axis in the eight open straight controls and
confirms the four closures. On the bend, two mouth distances guide a
1.4 Å probe around the turn without supplied points. With identical
endpoints the trial still gives 0.92 Å less room than the supplied
curve at the same limiting atom. See the [protocols and replay](corridor_paths.md).
These measurements leave both delivery counts unchanged.

**Shape on fixed supports, 2026-12-14.** [BenchLab](../../docs/content/benchlab/synthetic/void_with_island/shape.md)
and the [measurement record](shape_measurements.md) complete step 3
on the registered controls. Both island centroids are blocked within
one closed component. A free witness survives at each probe. Checking
the full union of adjacent boxes resolves the four remaining arm
centroids without moving any cut. The original archives remain intact.
The two delivery counts above are unchanged.

**Signed moments, 2026-12-14.** [Step 2 in BenchLab](../../docs/content/benchlab/synthetic/separated_gates/local_moments.md)
passed on the analytic controls, six-carbon gates and paired throats.
The 14 strict Python graphs contain 252 wet node observations.
All ten entries recombine at the original node and agree across
meshes on the same physical support. The coarse box check uses
independent geometry and a separate width budget. The
[derivation, scope and timings](local_moments.md) and the
[owning record](../pending_proposals/dfnd_channel_junctions.md#signed-moments-2026-12-14)
retain the limitations. The two plan counts stay unchanged.

On one CPU in `MolI_dev@3.14`, 99 focused calculation and regression
tests passed in 88.60 s elapsed below 303 MiB RSS. A separate set
of 28 documentation and tracking tests passed. Strict offline
HTML with cached Sphinx extensions, four downloads, the figure and
the notebook output replay passed. Ruff, focused mypy and both
offline indexes passed. Rust parity, the full suite and package
checks remain separate under #74 and #81.

**A plane through a wet region, 2026-12-14.** [Step 1 in BenchLab](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md)
passed on two tubes at three frozen probes on each of two meshes.
All 12 strict Python observations agreed with the validator on
volumes and exit ownership. At 2.15 Å the left side cuts through
one wet node on the 20-site mesh. The minimum error for a selection
of whole nodes is 0.035262 Å³, versus zero with 16 sites. Both
meshes recover the same physical volumes. At separation each child
belongs to one side and the whole-node error vanishes. This checks
a supplied partition. The [measurement record](../pending_proposals/dfnd_channel_junctions.md#dividing-one-wet-region-2026-12-14)
keeps the precision failure and its correction in the study writer,
costs, limitations and replay commands. The [prepared weights](../archive/dfnd_probe_configurational_weights.md#two-sides-of-the-same-throat-2026-12-14)
also agree across meshes. Wall areas remain open.

On Ixtlilton in `MolI_dev@3.14` the CLI run took 98.81 s on one CPU
with peak RSS below 163 MiB. The 112 focused checks passed in
146 s wall time below 361 MiB RSS. A separate log-ratio regression
also passed. Strict offline HTML with cached Sphinx extensions,
both downloads, the figure, notebook replay, Ruff, focused mypy and
both offline indexes passed. No public contract or classifier changed.
Rust parity, full-suite and package checks remain separate under
#74 and #81.

**Shared chamber volume, 2026-12-14.** The [complete partitions](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/cut_membership.md)
preserve the four distinct arm attachments. In the tighter chamber
the four east/north alternatives agree on 19.483 Å³ of chamber and
12.299 Å³ of arms. Another 6.076 Å³ can belong to either. Allowing
all twelve station combinations increases this last volume to
9.882 Å³. After local checks the wider model retains two choices
with 2.770 Å³ variable. Every positive box has compatible bounds
across the reference and all corresponding strict Python meshes.
All wet tetrahedra in this experiment fit wholly inside individual
boxes. The [study record](../pending_proposals/dfnd_channel_junctions.md#volume-shared-by-admissible-cuts-2026-12-14)
keeps the assumptions, control and reproduction commands.

On Ixtlilton in `MolI_dev@3.14`, measurement took 99 s wall time
on one CPU with peak RSS below 181 MiB. The 139 focused tests
passed in 112 s wall time below 365 MiB RSS. Strict offline HTML
with cached Sphinx extensions, both downloads, notebook replay,
the figure, Ruff, focused mypy and both offline indexes passed.
Rust parity, full-suite and package checks remain separate under
#74 and #81. The experiment adds no public classification rule.

**Paired volumes, 2026-12-14.** [The signed volume contrast](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_sides.md)
separates three identical contours in the original arm. At a probe
diameter it matches 16 of 24 measured labels including repeated meshes,
12 of 16 counting the tighter chamber once. The short arm has incomplete
support and the separate uniform tube has no selection. A change to
the distal throat can move the chosen plane. Three of four stable
choices over all lengths miss the design. In the reserved geometry
the independent hull check agrees with the strict Python DFN and
the public result contains one channel and four mouths.
The [study record](../pending_proposals/dfnd_channel_junctions.md#equal-lengths-on-either-side-2026-12-14)
keeps the checks, interpretation and reproduction commands.

On Ixtlilton in `MolI_dev@3.14`, measuring the paired volumes took
162 s wall time on one CPU and checking the reserved geometry took
32 s. Both peaked below 164 MiB RSS. The 118 focused tests passed
in 83 s wall time below 362 MiB RSS. They replay selected volume
calculations and the native transfer against frozen evidence.
Ruff, focused mypy and both offline indexes passed. Strict HTML
used cached Sphinx extensions. The four downloads reproduced the
notebook output streams and the figure matched the executed kernel
output. Rust parity, full-suite and package checks remain separate
under #74 and #81.

**Section shape, 2026-12-12.** The [matched edits](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_shape.md)
separate moving the construction window from tightening a distal
throat. All five checked hulls agree with DFND and yield one channel
with four mouths each. Seven of eight unique minima match the
construction. Twelve of thirteen exact ties recover the design only
after choosing the first section. Both misses share one asymmetric
patch. The original arm repeats the same outline three times.
The [study record](../pending_proposals/dfnd_channel_junctions.md#matched-throat-and-chamber-changes-2026-12-12)
keeps the numerical checks and transfer conditions. The experimental
selector stays in BenchLab.

On Ixtlilton in `MolI_dev@3.14` the original run and a separate
replay agreed on all 56 sections and five pairs of box and hull
checks (122 and 131 s wall time on one CPU, peak RSS below 169 MiB).
The focused suite passed 166 tests in 118 s wall time with peak
RSS below 365 MiB. Ruff and focused mypy passed. Strict single-worker
HTML used the cached Sphinx extensions. The downloaded notebook
and archive reproduced the saved output streams and the figure
matched the executed notebook. This study used the Python backend.
Rust parity, the full suite and package qualification remain separate
under #74 and #81.

**Paired walks, 2026-12-12.** The [fixed sections](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md)
separate first crossings from eventual arrivals. The area walk
preserves the north probabilities when only the subdivision of a
terminal section changes. When the interior changes, the two east
edits still give opposite east preferences. All 170 node and weight
combinations agree with separate stepwise propagation. See the
[study record](../pending_proposals/dfnd_channel_junctions.md#first-crossing-and-later-return-on-the-same-branch)
for reproduction. Neither endpoint rule qualifies automatic placement.

On Ixtlilton in `MolI_dev@3.14`, 143 focused tests passed in 114 s
wall time on one worker with peak RSS below 365 MiB. Five separate
local-window checks exercise the partition audit. A fresh kernel
ran the notebook. Strict single-worker HTML passed with cached
extensions. Running the downloaded notebook with its single archive
reproduced the output streams. Rust, the full suite, package and
interpreter checks remain separate under #74 and #81.

**Volumes and free areas, 2026-12-11.** The open hull and all five
boxes agree with the independent reference across five meshes.
We checked 36 regional volumes in 13 split tetrahedra and reconciled
80 seam crossings on both sides. The minimum area places N1 correctly
and E1 incorrectly on every mesh. The area walk places N1 correctly
on five and E1 on one. The [study record](../pending_proposals/dfnd_channel_junctions.md#free-volumes-and-crossing-areas-on-the-same-five-meshes)
links the geometry, tests and replay commands. These tests concern
one synthetic case and discrete walks without a calibrated clock.

One worker in `MolI_dev@3.14` reproduced the original mesh volumes
and all five area observations. The 153 selected tests took 142 s
wall time and under 375 MiB peak RSS. A fresh Jupyter kernel ran the
notebook. Strict HTML passed with cached extensions and the downloaded
files reproduce all printed results. This is a Python study. Full CI,
Rust, wheel and interpreter qualification remain separate under #74
and #81.

**Whole-branch costs and first passage, 2026-12-11.** The
[registered controls](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_mesh_protocol.md)
change the triangulation without changing the free center space.
The validator agrees on all 606 wet witnesses and 40 hull patches.
The free cut costs two throughout. The two north edits make the E1
costs reverse from 3/2 to 2/3. Both walking preparations also reverse.
The latter mesh puts E1 inside although the east window is upstream.
Both east edits put N1 outside by cost, reversing its baseline decision.
Do not promote either rule. The [issue record](../pending_proposals/dfnd_channel_junctions.md#whole-branch-cuts-on-five-meshes-of-the-same-chamber)
gives the commands and interpretation.

On Ixtlilton in `MolI_dev@3.14`, one worker reproduced the independent
archive byte for byte. The native five-mesh run took 30.8 s and the
independent replay 66.7 s, each below 190 MiB peak RSS. All 120
focused tests passed, including the live observation replay and
the previous branch study. Ruff, scoped mypy, offline indexes and
single-worker strict HTML passed using cached Sphinx extensions.
A fresh Jupyter kernel ran the notebook. The HTML downloads reproduce
its output streams. The study covers Python and static synthetic data.
Rust, full CI, package and interpreter matrix checks remain separate
under #74 and #81.

**Two mouths and a split within a tetrahedron, 2026-12-11.** In the
[paired mesh experiment](../../docs/content/benchlab/synthetic/two_chamber_tube/buried_split.md),
four contained balls preserve the excluded set while forcing a new
tetrahedron across the throat. The original search abstains on all
four modified meshes. Following the terminal triangles and keeping
wet regions distinct reproduces the 95 paired observations and both
selections. The independent validator agrees at all 12 checked radii
across the four controls and on all 46 local transfers. In both positive
cases node 7 alone interrupts passage when removed. At separation its
two descendants reach different mouths. Collapsing them into their
parent retains all 26 adjacencies and falsely restores the path.

The protocol `3a065eb`, independent reference `c3d6a2a` and selector
`ef697a1` preceded the native replay. See the [issue record](../pending_proposals/dfnd_channel_junctions.md#two-mouths-and-a-split-inside-one-tetrahedron)
for reproduction and limits. Use the regional graph even if carrier
adjacencies look unchanged. Keep layer counts, edge counts and physical
measures separate.

In `MolI_dev@3.14` the 105 focused tests passed serially, including
fresh reconstruction of both archives, local transfer, attribution,
the dry graph and reporting. Ruff, scoped mypy, the offline indexes
and a strict single-worker HTML build with cached Sphinx extensions
passed. A fresh local Jupyter kernel rendered the notebook. Both
positive cases reproduced its output streams from the HTML downloads.
These checks cover the Python checkout. Rust parity, an installed build,
full CI and the interpreter matrix remain with #74 and #81.

**Bounded refinement and split regions, 2026-12-11.** The
[second pass](../../docs/content/benchlab/synthetic/two_chamber_tube/closure_refinement.md)
retains all original observations. Four extra queries resolve the
2⁻²⁵ nm split. Three resolve a reversed closure. Identical observations
at all 28 radii leave the simultaneous and 2⁻³⁴ nm cases unresolved.
The [six-carbon replay](../../docs/content/benchlab/synthetic/separated_gates/region_transfer.md)
keeps both routes via B and D distinct. All four carrier adjacencies
survive at 1.4 Å but neither path does. The all-atom checker verifies
18 local parent assignments across three probe pairs and 17 more on
the late tube. Carrier 15 has no survivor there.

Protocols `1c52fe7` and graph rule `588d678` preceded the new controls.
The [issue record](../pending_proposals/dfnd_channel_junctions.md#competing-closures-and-region-correspondence)
gives the replay commands. In `MolI_dev@3.14`, 161 focused tests, Ruff,
scoped mypy, offline report and comparative checks and strict single-worker
HTML passed. The build used cached Sphinx extensions. Both notebooks ran
in fresh local kernels and reproduced from the four HTML downloads.
This delivery covers Python, one worker and static synthetic fixtures.
Rust parity, installed-package testing, full CI and platform coverage
remain separate checkpoints under #74 and #81.

**Earlier controls.** The [project audit](../project_audit_2026_12_11.md)
summarizes the coverage, defaults and decisions. The stage 5
[adaptive search](../../docs/content/benchlab/synthetic/two_chamber_tube/adaptive_throat.md)
selects the separating probe on three tubes. In the late tube node 15
vanishes exactly at separation. Keep its side unresolved. The
[four competing closures](../../docs/content/benchlab/synthetic/two_chamber_tube/mouth_competition.md)
retain the same search. A mouth closing first leaves one region.
An earlier throat closure with a resolved interval places all 18 carriers
on the expected sides, including four mouth seeds. Simultaneous closure
and an interval of 2⁻²⁵ nm give identical groups at all 20 radii.
Both first passes abstain.
The withheld probe confirms a split with both ends open in the latter.
The independent reference matches all 234 wet witnesses and 38 hull
patch witnesses in 13 checks, including both endpoints of abstentions.

**Local check of the competing closures.** Protocol revision `538637d`
preceded the observations. Run [the replay tests](../../tests/test_mouth_competition.py)
or `python -m devtools.benchlab.mouth_competition results.json.gz`.
The 122-test regression selection included the original graph search,
moving throat, graph boundaries, branch attachment, offset events,
radius tree, reader, attribution and reporting checks. Ruff, scoped
mypy, report and comparative indexes and strict single-worker HTML
passed. The build used locally cached Sphinx extensions. The executed
notebook and its three data files match the HTML downloads byte for byte.
An isolated replay of those downloads reproduced the printed results
and plot structure. This is source evidence on Python 3.14 and the
strict Python backend. Rust, a new wheel, the full suite and the Python
matrix remain separate. See the [version caveat](../project_audit_2026_12_11.md#how-much-has-actually-been-tested)
when reading the archived attribution.

**Local extinction and routes.** The [event refinement](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/event_resolution.md)
narrows the three occupancy and connection intervals to 2⁻²⁰ nm.
Complementary all-atom checks establish local survival at the lower
bounds and complete tetrahedral exclusion at the upper bounds.
Region 18 loses its direct competitor face earlier and reaches
the competing seeds through chamber seed 21. Regions 43 and 45
retain direct face transitions to both sides until their occupancy
brackets. The path distinction is useful as a descriptor. It does
not yet yield a boundary rule that recovers all three regions.

**Catalogue flasks at a matched probe.** At 1.4 Å the
[narrow neck](../../docs/content/benchlab/synthetic/flask_neck_narrow/index.md)
has a verified covered surface around the free center, and DFND
registers a `Void` there. The [wide neck](../../docs/content/benchlab/synthetic/flask_neck_wide/index.md)
lets a strict probe-center segment reach the hull and has one
`Pocket` with one `Mouth`. Python and Rust agree on each case.
Both exhaustive inventories and the native incidence agree. The
narrow hull has six components and five exterior openings, with
zero openings in the chamber. The wide hull has one component
and one opening. The rerun used one worker and a 900 s CPU limit
per process, with saved source-cell proposals. The narrow proposal
and final check took 568.9 s and 57.9 s. The wide stages took
542.1 s and 65.2 s. Each stage used under 150 MiB peak RSS.
These controls qualify chamber access, separate from the
four-mouth boundary-estimation question.

**First chamber boundary checked inside one channel.** The
[serial-neck study](../../docs/content/benchlab/synthetic/chamber_with_serial_necks/index.md)
registers a proximal east boundary at 2.5 Å and a narrower distal
neck at 7.5 Å. Independent central and hull checks match one wet
component with four mouths at 0.9375 Å. At 1.171875 Å the proximal
window remains reachable from the center and the complete distal
plane is covered. The first resolved local minimum matches 15 of
the 16 reference planes across four cases. It keeps the old east
position in the moved-neck control. The unique tightest sampled
section matches ten planes, misplaces the reserved east boundary
and leaves five ties. The 15-region connected chamber union has
zero symmetric difference with the independent target in this case.
The two-offset case still has a positive whole-region error bound.
Next compare chamber enlargement along the arm with the local
radius profile, using the moved and serial necks as fixed controls
and a new shape reserved for transfer. Keep #179 open before public
promotion. The section scan and verification each used one core,
under 160 MiB RSS, and took about 39 s and 33 s respectively.

**Area transfer at the chamber boundary.** The
[asymmetric-neck study](../../docs/content/benchlab/synthetic/chamber_with_asymmetric_necks/index.md)
uses bounded free areas at successive sampled clearance minima. The
control-calibrated factor of two corrects both the moved east window
and the offset west window in the reserved structure. The first radius
minimum obtains 18 of 20 planes across five systems and the area rule
obtains 20. Ten arms have only one resolved minimum. The independent
hull and box check agree with the native four-mouth component. The
26-region connected union misses zero volume with at most 10⁻¹² Å³
of excess volume. The one-core control scan, held-out scan and reference
took about 5 s, 12 s and 69 s, with peak RSS below 160 MiB. Under #179,
next challenge the rule with adjacent unequal necks and displace the
sampling stations relative to the known windows. Add off-axis sections
before generalizing to curved arms. The area rule remains in BenchLab.

**Adjacent necks expose two different failure modes.** The
[new case](../../docs/content/benchlab/synthetic/chamber_with_adjacent_necks/index.md)
retains the chamber window at 2.5 Å and brings the distal neck to 5 Å.
At 0.9375 Å the reference and strict DFN find one four-mouth component.
The 15-region support matches the reference chamber exactly. At 1.171875 Å
the proximal window is reachable and the distal cross-section is covered.
The frozen area rule chooses the distal neck on the aligned and
quarter-step grids. A half-step shift makes the sampled minima overlap
in adjacent pairs and neither rule selects any of the eight boundaries.
The aligned area-ratio intervals for the moved and adjacent east necks
are disjoint in the order that precludes a single skip threshold.
Under #179, first retain a spatial interval for a paired minimum and
verify convergence under local sampling refinement. Then test chamber
extent against sustained arm width on the moved and adjacent controls.
The scans and reference each used one core, under 160 MiB RSS, and
took about 58 s and 31 s respectively.

**Local clearance refinement and sustained arm width.** The
[shifted plane](../../docs/content/benchlab/synthetic/chamber_with_shifted_neck_plane/index.md)
tests paired minima without changing the chamber selection policy. A
common free point excludes an entire slab from the search. The three phase grids in
each of three systems contain all 63 independently certified minima in
position enclosures at most 0.0390625 Å wide, with at most nine new
midpoints per minimum. The shifted east window is at 2.734375 Å and
the strict graph agrees with its checked four-mouth hull. A separate
[arm-width diagnostic](../../docs/content/benchlab/synthetic/chamber_with_adjacent_necks/sustained_width.md)
bounds the mean area using the verified free volume of the terminal
2.5 Å sleeve. The first east section exceeds that mean in the moved
control. It lies below the mean in the separated, adjacent and shifted
controls. All three stages used one core and under 160 MiB RSS. The
minimum scan, reference and width pilot took about 40 s, 27 s and 15 s.
Under #179, measure section areas over refined position intervals and
test how to obtain an arm-width reference in short or tapered corridors
before selecting a chamber automatically.

**Interval areas and variable terminal arms.** The
[short-arm and taper comparison](../../docs/content/benchlab/synthetic/chamber_with_short_arm/comparison.md)
bounds the area at every position retained by the minimum refinement.
The enlarged first section of the moved control has 1.484–1.525 Å².
The adjacent control's window has 0.405–0.421 Å². Choosing the
terminal sleeve after the last constriction leaves 1.230469 Å in the
short arm and correctly retains its window. The raw terminal mean
misplaces the tapered window at 5 Å on all three grids. The half-area
stability check avoids that selection and leaves the separated-neck
control unresolved as well. Across 18 comparisons it returns 12
matched boundaries and six unresolved boundaries. The independent
checks and DFND agree on one four-mouth component in both new cases.
The scan, area and volume measurements, and independent geometry
checks used one core, under 160 MiB RSS, and took about 79 s, 38 s and
39 s. Under #179, test a local arm reference that retains width changes
along the path and distinguishes recovery after a neck from tapering.

**Longitudinal constriction and span profiles.** The
[mixed taper and neck](../../docs/content/benchlab/synthetic/chamber_with_taper_and_local_neck/index.md)
study combines interval area at constrictions with verified mean
area between them. The tapered case selects its correct first window
using the following span. Downstream recovery also resolves the
separated-neck control that the terminal stability check withheld.
The six earlier controls match on all three grids. The reserved taper
with a local constriction declines, recovers and declines again at
the tested stations. Its span means decline throughout, concealing
that recovery if read alone. The experimental rule leaves its window
unresolved on all grids and the raw terminal mean misplaces it.
All-atom geometry and strict DFND agree on the four-mouth channel
and the independently defined window is at 2.5 Å. The scan and
independent evaluation used one core, under 160 MiB RSS, and took
about 93 s and 25 s. Under #179, test how to establish a usable span
near the chamber in mixed profiles and reserve a new transfer case.

**Local support near adjacent restrictions.** The
[nearby-tight-neck study](../../docs/content/benchlab/synthetic/chamber_with_nearby_tight_neck/index.md)
keeps the chamber window at 2.5 Å and moves the tight downstream
plane to 4.21875 Å. Two area rules recover the prior mixed profile.
The two-sided rule chooses 4.21875 Å in the new case on all three
grids because the downstream mean falls to 0.265 Å² below the
window's 0.405–0.421 Å². Comparing to half the preceding mean
recovers all 24 window comparisons. The exact factor range on
this panel is near 0.455–0.582 and the same two-sided factor cannot
fit the moved and nearby controls. The reference and strict DFN
agree on the four-mouth channel and four sealed cavities by matching
all 87 local-region witnesses. The scan and full reference took about
45 s and 47 s on one core, each below 160 MiB peak RSS. Under #179,
vary the inner anchor and test multiple constrictions inside the chamber.

**Sensitivity to the inner span start.** The
[two-internal-neck case](../../docs/content/benchlab/synthetic/chamber_with_two_internal_necks/index.md)
and eight controls use the same half-mean factor on three station
grids. Starting the first span at 1.25 Å recovers all 27 windows.
Starting it at 0 or 0.625 Å advances the result in the moved-neck
control and the new case, leaving 21 matches per start. At
1.875 Å there are six matches, 18 misplacements and three unresolved
decisions. All grids agree at each start and no result reaches
agreement across all four starts. At probe radius 1.26953125 Å,
an independently checked path past both internal constrictions
and the center belong to the same sealed region. The full east
window at 7.5 Å is covered. The strict DFN and verifier match all 56
local-region witnesses across the six closed components at the larger
probe. The sweep and the full reference used one core, below 160 MiB
RSS, and took about 145 s and 55 s. Under #179, qualify window evidence
from a radius-dependent loss of access and compare it with the
area profile before choosing a center-independent boundary rule.

**Loss of access as the probe grows.** The
[wide-window transfer](../../docs/content/benchlab/synthetic/chamber_with_wide_window_and_distal_neck/index.md)
and four controls track the center, fixed span witnesses, and whole
plane coverage. The first sampled loss of the east mouth anchor
locates two of five windows. The cut just above the unchanged west
window's contact radius locates four. The nearby-neck case loses
its witness just beyond the blocked window, so it does not show two
occupied spaces splitting there. In the reserve the east window
remains open at that radius and the covered section at 5 Å becomes
the center-facing block. A later cut reaches the correct window in
that case and advances to an internal constriction in the moved-neck
control. Independent and native checks agree on all 12 sampled cuts.
The native scan took about 18 s. The independent cases took 34–75 s
each, with up to two one-core jobs after the pilot and each below
160 MiB peak RSS. Under #179, compare the sequence of changes in
access with the section-area profile before promoting either cue.

**Closure order and off-axis access.** The
[laterally offset window](../../docs/content/benchlab/synthetic/chamber_with_laterally_offset_window/index.md)
replays five east arms and adds an aperture with four cardinal atoms
shifted laterally by 0.15625 Å. The first full-plane closure and
the smallest open area select the same stations and match only two
of six registered windows. In the offset case straight-segment
contact occurs near 1.171875 Å and complete coverage near 1.328125 Å.
The verifier certifies an off-axis path at 1.26953125 Å. The native
and reference checks agree at both cuts. A targeted volume certificate
finds 0.00028522 Å³ in the nearby-neck span whose witness is excluded.
The scan, transfer checks, and targeted reference took about 29 s,
68 s, and 5 s on one core per job, each below 160 MiB peak RSS.
Under #179, test how multi-arm incidence and persistent span volumes
can constrain a common chamber boundary without imposing a radius
or an area threshold on each arm.

**Shared chamber across staggered cuts.** The
[four-arm comparison](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/index.md)
recovers all four windows at the late cut in the wider variant.
Increasing only the two north cap radii closes an interior north
plane before the central path across the true east window is
lost. At 1.318359375 Å both exact predicates hold. Monotonicity
rules out a single radius for the desired two span attachments
in that tighter variant. The east sleeve retains 0.283609 Å³
in the sealed center at the earlier cut. The disconnected
north sleeve retains 0.162164 Å³ at the late cut. DFND agrees
with the independent witness partitions and component opening
counts at all eight cuts. The scans took 17–19 s and the
references about 120–122 s on one core per job. Peak RSS
stayed below 160 MiB per job. Under #179, compare local
window candidates at different radii and check their joint
attachment to a common open-probe chamber before assigning
them to a feature.

**Local windows and their shared open support.** The
[local-window comparison](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/local_windows.md)
checks eight station candidates per variant. Each has a bounded
closure radius and volumes on the two occupied sides. All 12
window combinations meet the geometric attachment test in both
models. Local volume and area comparisons retain two combinations
in the wider model and four in the tighter model. Ranking by
relative width loss selects four correct windows in the wider
case and three in the tighter case. The tighter north internal
constriction has a stronger width loss than the true window
despite both giving compatible open attachments. Retain their
ambiguity at the interpretation stage. The two-chamber transfer
finds the central separator and preserves each chamber's own
mouth. The wider/tighter experiments took about 50/53 s and the
transfer took about 3 s, one core per job, below 155 MiB peak RSS.
Under #179, compare the multiradius ancestry of chamber-side
regions for these alternatives before promoting a window rule.

**Span history through different attachment losses.** The
[fixed-span sweep](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/span_history.md)
classifies each clipped free piece by full-hull access to the
center and its selected terminal face. Every surviving child
maps to its preceding clipped parent. The sequence both targets,
center only, then neither occurs in the first north span and
the first two east spans. Only the north span is inside the
registered chamber. At the first east loss the distal span
still reaches the open east face. At the first north loss the
north face is completely covered. The independent verifier
agrees on the 15 clipped representative assignments and opening
counts at the three checked cuts. The eight-cut sweep took
34 s, and the full-hull references took 85 s. Both used one core,
below 172 MiB peak RSS. The next experiment isolates the effect
of the north terminal opening.

**Terminal opening and interior branch order.**

The [terminal control](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/terminal_control.md)
registered in `7c5d736` decreases four atomic radii at the far end of
the north arm. The reference window and internal restriction have
unchanged closure brackets. At 1.26953125 Å the center has lost access
to the north opening in both models. The widened outer span still
has 0.435168 Å³ connected to the ocean. This reproduces the distal east
signal at a true window. With decreasing radius the exterior east
span joins the center before the interior north span in both models.
No single ancestor of the center recovers the desired two witnesses.

The eight-level trees differ at the largest probe, where the widened
north tip retains a separate enclosed region. The seven smaller levels
have matching interior trees, including unmarked components, and
different opening counts. This restricted comparison and both extra
1.5625 Å checks follow the original five registered checks. All seven
checks agree on 31 component assignments, 10 openings, 39 incoming
links and 28 clipped witnesses. The eight-level comparison took
43.4 s and the independent registered and extra checks took 126.1
and 46.4 s respectively. Each ran on one core below 178 MiB RSS.
The tree replay with per-cut attribution reproduced the checked
scientific records byte for byte after separating the attribution.
See [the experiment](../../devtools/benchlab/terminal_control.py)
and [its guards](../../tests/test_terminal_control.py).

On Ixtlilton in `MolI_dev@3.14`, 114 targeted checks passed, including
the chamber, tree, reader and reporting tests. Ruff, the scoped mypy
check and strict single-worker Sphinx build passed. A fresh kernel
reproduced the figure byte for byte with only the downloadable notebook
and its three data archives. This checkpoint leaves the full suite,
installed package and Python matrix to their own validations.

**First passage from a surviving branch.** The
[protocol](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_attachment_protocol.md)
uses the radius tree to select branches and the 0.9375 Å graph to
follow the probe. Equal node starts give inward probabilities of 22/35
for N1 and 1/2 for E1. Starting uniformly in the larger probe's
available volume gives 69.89–73.12% and 59.72–60.38%, respectively.
The east walk is symmetric between targets, but its inward starts
carry more volume. A volume-only rule would include an exterior span.
The north terminal edit leaves both results unchanged. Widening the
interior changes the north starting weights on the same network.
No public assignment follows from this experiment.

The independent reference agrees on 265 regional witnesses, 25 anchor
assignments and ten fixed-box volume totals across five larger-probe
cuts. The [walk calculation](../../devtools/benchlab/branch_attachment.py)
solves the hitting probabilities exactly and checks the sparse solve.
The reference covers the geometry. It does not calibrate the walk.
The five observations took 23.1 s and the independent checks took
148.3 s in three serial batches, each below 170 MiB RSS on one core.
On Ixtlilton in `MolI_dev@3.14`, 187 focused tests passed, including
[archive replay and a live attribution check](../../tests/test_branch_attachment.py).
Ruff and scoped mypy passed. The strict single-worker HTML build
used documentation extensions from the local Conda package cache
on its temporary import path. A fresh kernel reproduced the figure
byte for byte with only the three downloads. Full-suite, installed-package
and Python matrix checks remain separate.

**Two-terminal graph controls.** The [comparison](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/graph_boundaries.md)
uses two floods, extreme minimum edge cuts and unit-conductance currents
on the same finite crossing graph. On the symmetric tube, hops and
voltage place all eight nonterminal nodes correctly. Seven cuts have
the same minimum cost. On the staggered chamber neither E1 nor N1
receives unanimous votes from its own nodes. Both terminal pairs
have effective resistance 7/4 and minimum capacity two. Keeping N1 whole
costs three crossings toward the center and four outward. E1 costs
three either way. This last constraint is exploratory.

The [four-ring pair](../../devtools/benchlab/moving_throat.py) has the
same 18 carriers, crossings and mouth supports at 2.15 Å. The reference
side changes for six nodes. At 2.20 Å both arms separate. The paired
graphs recover 27 of 28 nonterminal assignments, with the loss of node
15 in the late model checked on its full tetrahedron. All four global
inventories agree on the 71 regional witnesses and opening counts.
This is a limit on the information in a single crossing graph. The
larger radius was chosen from the model. No automatic selection,
physical conductance or public promotion is established.

On Ixtlilton with `MolI_dev@3.14` and one core, 205 focused tests
passed in 70.2 s, including both new studies, the chamber controls,
attribution, documentation and reporting. Ruff, scoped mypy and
the offline indexes passed. The strict HTML build used documentation
extensions from the local Conda cache. Separate kernels reproduced
both figures byte for byte from the five downloads. See the
[captured graph timings](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/graph_boundaries.md#cost-on-the-captured-graphs)
for the measured scope. Full-suite, installed-package and interpreter
matrix checks remain with the regular validation checkpoints.

**Adaptive probe choice.** Starting at 2.15 Å, one doubling and 18
midpoint queries on a fixed mesh bracket the separation within
0.00000821 Å in each tube. The [search](../../devtools/benchlab/adaptive_throat.py)
was frozen at `d32665b` before the five-ring transfer. Its selected
radius is 2.256432152 Å there, where the former 2.20 Å still passes.
The [independent checks](../../devtools/benchlab/adaptive_throat_study.py)
agree on all 119 witnesses and opening counts at the six endpoints.
The searches take 0.66–0.88 s each, including the 19 extra strict
Python queries and excluding initial construction and reference checks.
The endpoints resolve 47 of 48 nonterminal assignments without a
wrong label. These are three controlled tubes, including two used
in development. The proof for the late loss uses the limiting ring
and all four carrier corners. A numerical tie alone cannot establish
simultaneous events in another model. Neither public assignments nor
stage acceptance changed.

On Ixtlilton in `MolI_dev@3.14`, 115 focused tests passed in 35.2 s,
including the adaptive search, the transfer, prior tube and branch
controls, attribution and reporting. Ruff, scoped mypy, offline
indexes and single-worker strict HTML passed. Documentation extensions
came from the local Conda package cache. The downloaded notebook
reproduced its output byte for byte from the single saved archive.
The full suite, installed package and Python matrix remain separate.

**New synthetic units.** The four-mouth receiver accepts the
[two-offset chamber](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/index.md)
and its independently located sealed descendants. The frozen
adaptive procedure adds no regions. Independent split-carrier bounds
put its open error at about 0.132451–0.134013 Å³, while a connected
whole-region comparison puts the optimum between 0.028831 and
0.030393 Å³. Three almost entirely interior regions account for
roughly 0.103620 Å³ of avoidable error. Their chamber and competing
connections disappear in the same respective sampled intervals as
their own regional support. The open-boundary transfer criterion
fails on this independently registered geometry. Discuss how to
characterize regions that lose occupancy before a separating cut
is sampled. [#179](https://git.uibcdf.org/MolI/topomt/issues/179)

The original [catalogue slab pore](../../docs/content/benchlab/synthetic/slab_pore_r4_t6/index.md)
now has its own BenchLab unit. The all-atom reference certifies a
vertical path between two distinct hull openings at 1.4 Å. Both
strict backends and the public channel agree. This is a through-pore
control with a focused reference rather than a four-mouth chamber
test.

**Order of connection loss.** The 255-cut sweep has identical
Python and Rust results. The only excluded regions with touching
closure intervals are the north offset's region 4 and the south
offset's region 8. One registered midpoint refinement separates
both pairs of intervals and recovers those two regions. Both
connected selections attain their measured whole-region minima,
0.026471 and 0.016445 Å³. The five replay controls retain their
previous selections. At 1.259765625 Å the independent hull check
matches all eight components in each offset and confirms the target
memberships on the chamber side. Next freeze a new window geometry
and score the complete adaptive rule on it before a public decision.
[BenchLab sweep and physical checks](../../docs/content/benchlab/synthetic/chamber_with_four_windows/closing_connections.md)

**South-offset regional limit.** The initial hop comparison excludes
region 8 with a strict preference for the competing seeds. The
independent volume partition puts 0.088139 Å³ of its volume inside
the chamber and zero outside. Adding it to the frozen support
obtains the certified minimum among connected unions of whole regions,
0.016445 Å³. Regions 7 and 20 cross the north and south box faces
and account for the residual. At both offsets, recovering one
entirely interior region yields most of the improvement possible
with whole regions. The next candidate can focus on the regional
assignment and use closing transitions and preserved lineage as
evidence. Discuss the criterion before changing the runtime.
[Regional comparison](../../docs/content/benchlab/synthetic/chamber_with_four_windows/geometric_votes.md#what-can-whole-regions-recover-at-the-south-offset)

**Geometric vote transfer.** At 0.9375 Å the held-out south offset
has four mouths in one component, four separate cavities and a
sealed central chamber at both larger radii. The two witness distance
criteria produce the same selections across seven cases. They retain
the north offset's 0.148340 Å³ error, add 0.088139 Å³ of exterior
volume on the south offset and regress all five replay controls.
The south offset already misses 0.096362 Å³ before its only initial
hop tie is considered. Use both offsets before proposing another
boundary criterion. The south offset requires examining the strict
hop assignment as well as the ties. [BenchLab results](../../docs/content/benchlab/synthetic/chamber_with_four_windows/geometric_votes.md)

**Current boundary result.** At 0.9375 Å the straight chamber is an
exact union of whole regions. The offset chamber has a certified
minimum error of 0.026471 Å³ for a connected union. Correcting the
vote on region 4 alone reduces the frozen relative-profile error by
0.121869 Å³. Two other regions cross the north and south central-box
faces. Recovering the exact physical box would require their partial
supports. That bound applies to the original offset and its registered
reference box. [Whole-region error bounds](../../docs/content/benchlab/synthetic/chamber_with_four_windows/whole_region_limit.md)

**Closed lineage.** Following the unique four-mouth component resolves
the offset case's initial abstention. Both closed chamber identities
match the reference and five earlier controls reproduce their
predictions. On the open cut a region of 0.121869 Å³ wholly inside the
chamber receives a strict arm vote. The relative rules miss 0.135105 Å³
and include 0.013235 Å³ of exterior space. There are no equal profile
votes in this case. Review the open boundary estimator before a
catalogue promotion. [Recorded scores and reproducible controls](../pending_proposals/dfnd_channel_junctions.md#scope-the-offset-window-lineage-to-its-four-mouth-component)

The tube, groove and cube review in [#180](https://git.uibcdf.org/MolI/topomt/issues/180)
confirms distinct levels of evidence for physical openings, the native
topological family and local morphology. The
[public projection audit](../../docs/content/benchlab/synthetic/public_projection_audit.md)
checks the six wall profiles and six window profiles. Use the strict
route for physical connectivity and retain the documented policy
differences before deciding the public terminology.

**Offset experiment.** Moving the east aperture 0.625 Å north
preserves four exterior mouths and four central-box windows. The all-atom
checker verifies the displaced path at 0.9375 Å and sealing at 1.328125
and 1.40625 Å. The open hull also gains two sealed cavities outside the
central box, each approximately 0.000132866 Å³. Python and Rust agree
with all six reference inventories, and the independent checker matches
all DFN witnesses on the offset open cut to their physical components.
The experimental estimator abstains on the offset case because its
guard requires one wet component in the full open hull. The straight
control still returns both tie policies on the matched probe schedule.
[Offset window measurements and notebook](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window.md)

**Resume from the offset window evidence.** The
[registered protocol](https://git.uibcdf.org/MolI/topomt/commit/0ed385e323fa23eec2b29dd3977bc760bb1b5264)
and [frozen model predictions](https://git.uibcdf.org/MolI/topomt/commit/ea5b0d0849eb59fabe8ea8a1af0f6727d192563b)
precede independent scoring. Run the saved evidence checks in
`MolI_dev@3.14`.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_offset_window.py
```

Use `tests/test_component_scoped_lineage.py` to check the scoped origin,
the five control predictions and the retained failure in open scoring.
The equal-vote question remains open. Discuss the open-boundary error
before changing the scientific rule.

### Earlier controls and other open decisions

Removing one flank atom 5 Å from the
center opens a blind branch beyond the east window. The independent
reference certifies a single attachment and 3.257946 Å³ of exterior
volume gained at 0.9375 Å. The open DFN goes from 57 to 61 regions and
84 to 88 adjacency pairs with four exterior mouths. Python and Rust
agree. The same two relative-profile ties remain entirely central, and
including them recovers 0.072198 Å³ with zero excess. Both backends follow
the independently located sealed chamber at 1.25 and 1.328125 Å.
[Blind branch controls and notebook](../../docs/content/benchlab/synthetic/chamber_with_four_windows/blind_flank.md)

**Resume from the blind branch evidence.** The
[registered protocol](https://git.uibcdf.org/MolI/topomt/commit/b4cbd2473fe5119d8c053d76799d5112fe94f9a0)
and [frozen graph predictions](https://git.uibcdf.org/MolI/topomt/commit/7916b2ab350ca4ee48c4853128ac911b61189f32)
precede all physical volume measurements. Check the saved case from the
checkout root with `MolI_dev@3.14`.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_blind_flank.py
```

The [developer record](../pending_proposals/dfnd_channel_junctions.md#add-a-blind-branch-just-outside-the-east-window)
contains the complete replay. The branch attachment and tip lie on
different regions from the three recorded ties, so this control repeats the
same equal profile as the straight arm.

Widening one or both flanks immediately
outside the east window gained 1.580297 and 3.160594 Å³ in the arm at
0.9375 Å. Both models preserve the open chamber and the unweighted
graph matched by source atoms. The two equal votes per treatment repeat
`[-1, 3, 3, 5]` and lie entirely inside the chamber. Including them
recovers the complete chamber with zero excess volume. The exterior hop
tie receives a strict arm vote. The independent reference and DFND also
locate the same enclosed central component at both larger radii.
[Window expansion measurements and notebook](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_expansion.md)

**Resume from the window expansion evidence.** The
[registered inputs and protocol](https://git.uibcdf.org/MolI/topomt/commit/1f52b3dabe2a2100ab625d568402919a31e16aa7)
and [frozen graph predictions](https://git.uibcdf.org/MolI/topomt/commit/df87bd4d23598c7527f280d564482fd12a62d338)
precede the checked volumes. Run the saved-evidence checks from the
checkout root with `MolI_dev@3.14`.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_window_expansion.py
```

The [developer record](../pending_proposals/dfnd_channel_junctions.md#widen-one-or-both-flanks-just-outside-the-window)
contains the complete replay commands.

In the two bent-arm controls, the strict
Python and Rust DFNs agree with the independent all-atom reference on
the component and mouth counts at all three probe radii. The four regions
with equal profile votes lie inside the open chamber. Excluding them misses
0.072198 Å³ in each structure. Including them gives zero missed and zero
excess volume. The nearer bend also has two exterior regions tied on the
initial hop distance. Both receive a strict arm vote in the second step.
All four equal votes repeat the same profile, `[-1, 3, 3, 5]`, observed
earlier in the straight long arm. [Results and region-by-region notebook](../../docs/content/benchlab/synthetic/chamber_with_four_windows/elbow_controls.md)

The bent-arm experiment has three fixed revisions.
[Protocol and atoms](https://git.uibcdf.org/MolI/topomt/commit/5f92e1e8af85ea36859dfc98b45ce92a4a4b9d3d)
precede the [graph predictions](https://git.uibcdf.org/MolI/topomt/commit/6f9ec3ff1ed9aaf778e127c48bb0fa811f556fc7).
The [validated result](https://git.uibcdf.org/MolI/topomt/commit/990cae4a9ef98149fcc9bc4fa18f7a1702a3098d)
includes the reference, scores and executed notebook. The notebook and its
four input files are versioned together. From the checkout root in
`MolI_dev@3.14`, run the tests for the saved geometry, artifact
identities and outcomes.

```bash
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_four_window_elbows.py
```

All five tests passed from a clean checkout of `990cae4` on 2026-12-10
using the versioned case files and the development environment.

For a fresh computation, the [reproduction commands](../pending_proposals/dfnd_channel_junctions.md#what-does-a-bent-arm-do-to-undecided-chamber-regions)
use one worker, temporary outputs and both strict backends. The
[Rust companion](../../devtools/benchlab/rust_clipping/README.md) supplies
the compiled backend. The result revision passed 67 focused tests and a
strict documentation build covering 292 HTML pages.

The [paired straight-arm controls](../../docs/content/benchlab/synthetic/chamber_with_four_windows/neck_controls.md)
tested the five ties from the [original chamber study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/track_chamber.ipynb).
Moving the east neck added 3.870102 Å³ of central space in the registered
east strip. Moving only the mouth preserved the chamber. Excluding equal
profile votes missed 0.072198 Å³ in the long arm. Local enlargement retains
its own acceptance criterion.

Under [Forgejo #178](https://git.uibcdf.org/MolI/topomt/issues/178), the internal
point query now finds the shell origin's opening at 1.4 Å, enclosure at 3.0 Å
and exclusion at 5.0 Å. Both strict backends reproduce the stored escape bracket
and locate the two separate regions inside one tetrahedron of the six-atom
control. [Measured results and reference inputs](../pending_proposals/dfnd_anchored_escape.md)

The sealed dumbbell now distinguishes interior communication from access to
the hull. In the pinhole shell, the same interior point gains or loses a
specific off-axis mouth as the probe changes. In the [thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md),
the midpoint reaches both ends at 1.4 Å and remains in one of four enclosed
regions at 1.7 Å. Fixed witnesses from all four map back to the same channel.
At the [tetrahedron centroid](../../docs/content/benchlab/synthetic/regular_tetrahedron/index.md#how-much-does-the-choice-of-atomic-radius-matter)
ten endpoint models distinguish robust escape, enclosure, exclusion and
dependence on the assigned atomic radii.

The [probe-radius merge tree](feature_and_motif_development_plan.md#probe-radius-merge-tree)
now follows every finite region and hull opening across the sampled cuts.
The new twelve-ball tube supplements the frozen PDB catalog. At 2.78 and
2.20 Å each chamber reaches only its own end. At 2.15 Å both ends are still
distinct and the chambers join inside the hull. Its independent whole-hull
validator and the analytic thresholds agree with the two strict backends.
The [shell study](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb)
now measures 110.1056 Å³ of newly habitable space and 9.8284 Å³ of
previously enclosed space when the probe shrinks from 3 to 1.4 Å. The
equatorial sections sum to the whole hull. The groove and the tapered
tube pass their contrasting support tests.

The [chamber with unequal necks](../../docs/content/benchlab/synthetic/chamber_with_unequal_necks/index.md)
is a second analytic supplement to the frozen PDB catalog. At 2.32 and 1.88 Å
only the left mouth reaches the chamber. At 1.84 Å both entrances give
access to the same 8.8357 Å³. The full-hull validator, independent section
volumes and both DFND backends reproduce the expected spatial order and the
tie between chamber halves. The fixture and its reference were fixed in
`64454fa` and `c25f5aa` before the first native run.

The [local exit and wall study](../../docs/content/benchlab/synthetic/local_exits_and_walls.md)
qualifies the tube's sealed central wall and the groove's upward exit over
a 16 × 4 Å footprint between its middle and top layers. Both cubic lattices
retain the 49 independently matched openings and local upward exits at all
seven stations. The [catalogue alternatives](../pending_proposals/dfnd_channel_wall_evidence.md#measurements-and-catalogue-decision)
await maintainer review.

On the [Y-junction control](../../docs/content/benchlab/synthetic/branched_tube_y/junction.ipynb)
at 2.4 Å, the independent checker proves the terminal arms separate outside
the central 4 Å half-width cube. Python and Rust agree on the unique minimum
of the sum of per-opening hop counts. Its probe position lies 4.445 Å from
the construction origin, outside the predeclared 2.5 Å tolerance. All four
graph cuts count three openings, but only the eastern distal position
retains its expected arm in every cut. The bent control has two channel
arms.

The follow-up [first-exit experiment](../../docs/content/benchlab/synthetic/branched_tube_y/first_exit.ipynb)
finds that each distal anchor favors its own mouth. The most balanced fine
and grouped positions lie 1.067 Å and 0.880 Å from the Y origin. A control
with unequal arm lengths separates exit balance from geometric branching.
The fronts from each Y opening separate the correct three arms, but their
union is disconnected. Review that support with the maintainer before a new
localization rule. [Geometric decision under #179](../pending_proposals/dfnd_channel_junctions.md#individual-opening-fronts-and-competing-exits-2026-12-07)

The [graph-only intervention](../../docs/content/benchlab/synthetic/branched_tube_y/graph_arms.ipynb)
finds a single connected separator using the largest detour between any pair
of mouths. It retains the three distal arms and also detaches one isolated
region. All 31 separator members and the full partition are saved. Use
this result as the baseline for a smaller graph-based support under #179.
Users can already request the two per-mouth descriptors for any eligible
strict DFND channel. [First-passage progress](../archive/dfnd_patch_first_passage.md#per-mouth-descriptors-on-a-public-channel)

The [outward-walk experiment](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#can-walks-directed-away-from-one-mouth-find-the-fork)
qualifies the distal arm assignments, but the three entry-specific boundaries
do not coincide. The directed rule makes very few walks successful on
both connected channels. The follow-up records witnessed level steps and
inward steps needed to route through the original construction landmarks.

Allowing level steps after local pruning leaves one closed two-region
trap on the eastern-entry Y. Reverse reachability from the western and
northern exits retains 71 of 85 regions and all four hull patches.
All 10,000 walkers on those regions exit. [Pruning experiment](../archive/dfnd_patch_first_passage.md#nondecreasing-walks-after-pruning-the-eastern-entry-graph)

The same experiment from each of the three mouths identifies 55 as the only
region with an immediate choice of both remaining arms for every entry.
All 30,000 walkers exit. The three entries agree on 24 eastern, 13 western
and 10 northern arm regions. On the full DFN the shortest bypasses of 55
cost two extra hops between east and north, four between west and north
and zero between east and west. Their complete shortest supports exclude
the reference region 20. The [combined arm measurements](../pending_proposals/dfnd_channel_junctions.md#comparing-arm-membership-with-the-other-channel-measurements)
give the conditional exit ranges and equilibrium volumes. The first two
four-mouth tree controls distinguish a crossing from two successive Ys
for every entrance. The independent [atomic crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/index.md)
and [paired forks](../../docs/content/benchlab/synthetic/paired_channel_junctions/index.md)
now recover the respective degrees and internal corridor. The 31-region
Y band can be thinned to 7 or 8 regions. Both cuts retain all three
distal arms but exclude the origin. Compare that spatial ambiguity with
the distinct roles of 55 and 20 before changing a junction rule. From
the east, 9,808 of 10,000 original uphill walkers are trapped. In the
reverse experiment all 20,000 walkers reach the east without pruning.
[Paths and trap regions](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#which-routes-reverse-and-where-do-walks-get-trapped)

The [two-mouth side-arm notebook](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/side_arms.ipynb)
compares four gate configurations with independent whole-hull references.
Closing the only interior window converts the distal space to a void. With
the return open, all six distal DFN regions lie on simple through routes
and none can finish an uphill walk to the opposite mouth. This motivated the wide-attachment
control below. Keep #179 open for the chamber with windows and the spatial
junction criteria.

The [bottom-up notebook](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/bottom_up.ipynb)
raises the cut from the deepest regions to all exterior mouths. One depth
group recovers the entire off-transit side group at 7 hops (20 regions)
with the left gate open and at 6 (21 regions) with the right gate open.
The return loop still has four maximum plateaus. The [study record](../pending_proposals/dfnd_channel_junctions.md#raising-the-cut-through-a-wet-component)
keeps the depth evidence for #179 separate from the physical window checks.

The [wide-window control](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/index.md)
now supplies two region-disjoint routes across one certified interior
window. All 63 wet regions participate in simple through routes. The
public bottom-up sweep groups all distal carriers at 13 hops and first
touches the middle trunk landmark at 9. The arm-extent decision and the
chamber with windows remain with #179. The
[five-state spatial comparison](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/index.md#how-far-does-the-arm-extend)
recovers each narrow arm exactly at one cut. The wide partition exists on
the DFN but no depth cut reproduces its 22 distal regions. Region IDs,
crossings, error bounds and the closed control are available in the notebook.

The [depth-profile notebook](../../docs/content/benchlab/synthetic/branched_tube_y/profiles.ipynb)
puts the volume and two mouth-specific descriptors beside each other on the
same regions. Grouping at fixed nearest-mouth depth conserves layer volumes
but can combine different distances to the other mouths.
The [wall area by source atom](probe_thermodynamics_and_kinetics.md#wall-area-from-the-change-in-habitable-volume)
study needs local volume weights at its own stated supports.
The first trajectory for probe passage will test [two gates opening in sequence](dynamic_topology.md#passage-through-two-gates-in-time-order).
The [geometric stages](feature_and_motif_development_plan.md) and the
[probe studies](probe_thermodynamics_and_kinetics.md#how-to-carry-the-study-into-benchlab)
give the remaining dependencies and tests. These are planned deliveries.
The latest executed common replay covers 33 of 72 geometries and 75 probe
profiles, detailed below.

## Thin-tube radius series and cubic lattice windows (2026-12-05)

The common strict-topology replay now covers 33 of the 72 distinct catalog
geometries and 75 probe profiles on those geometries. The 73 stored PDBs
include the historical 2.5 Å tube alias with the same coordinates and a
legacy encoding. Another 39 geometries remain to enter the common replay.
Earlier standalone studies also cover selected inputs, including the
[two straight tubes](../../docs/content/benchlab/synthetic/tube_reference_comparison.md).

| BenchLab unit | Probes (Å) | Free regions / hull openings | Independent observation |
| --- | --- | --- | --- |
| [Thin tube, 2.0 Å radius](../../docs/content/benchlab/synthetic/pathological_thin_tube_r20/index.md) | 0.05, 0.4, 0.7, 1.4 | 3 / 21, 5 / 0, 0 / 0, 0 / 0 | Only the lower terminal faces have an end opening at 0.05 Å. At 0.7 and 1.4 Å all 79 full-dimensional tetrahedra and their adjacency remain in the dry graph. |
| [Thin tube, 3.0 Å radius](../../docs/content/benchlab/synthetic/pathological_thin_tube_r30/index.md) | 0.4, 0.7, 1.4 | 1 / 2, 1 / 2, 3 / 0 | The smaller probes have a straight through-path. The 1.4 Å probe can occupy three enclosed regions. |
| [Thin tube, 3.5 Å radius](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md) | 0.4, 0.7, 1.4, 1.7 | 1 / 4, 1 / 2, 1 / 2, 4 / 0 | The 1.4 Å probe reaches both ends along the axis. At 1.7 Å the free midpoint belongs to an enclosed region. |
| [Regular cubic lattice](../../docs/content/benchlab/synthetic/pathological_perfect_cube/index.md) | 0.4, 1.4 | 1 / 49, 1 / 1 | At 0.4 Å an opening occupies each of 48 sampled-face windows. The exposed sides share a further opening at both probes. |
| [Displaced cubic lattice](../../docs/content/benchlab/synthetic/pathological_jittered_cube/index.md) | 0.4, 1.4 | 1 / 49, 1 / 1 | All 49 openings correspond at 0.4 Å. The nominal center of one window is covered while another part of that window stays open. |

Both backends on `a4fbf77` match 1,206 region witnesses and 276 hull-face
witnesses each. The cube comparison also locates all 48 window openings
from their exact free boundary vertices. At 0.4 Å the regular lattice has
zero nonpermeable boundary carrier faces and yields `Percolating` without
public mouths. The displaced lattice has 19 such faces and yields a
`Channel` with 49 mouths. The physical region and opening incidence match
across both models. The public family and mouth promotion depend on the
carrier boundary by the current
[classification rule](../../docs/content/dfnd/classification.md). The
[wall-evidence study, Forgejo #180](../pending_proposals/dfnd_channel_wall_evidence.md)
records the observations and alternatives for maintainer review.

The initial comparison flagged the regular cube because its public
assertion assumed every opening becomes a `Mouth`. The revised replay
checks all graph openings and the documented promotion rule. It verifies
distinct opening support in each sampled lattice window. The exact
reference covers strict connected regions, hull openings and their
incidence at the recorded probes. Aperture areas and accessible volumes
require their own measurements.

Proposal and comparison take 170.57 s on one CPU with one DFND worker.
The exact window checks take 25.30 s. Peak scientific RSS is 302,076 KiB.
The [shared run](../shared_development_data.md#dfnd-comparison-checkpoint)
keeps the proofs, original diagnostics, stage measurements and replay.
All 165 catalog replay, inventory and reporting tests pass in
`MolI_dev@3.14`. Ten notebooks execute, and Sphinx renders fifteen study
pages with ten byte-matched downloads. The full package and interpreter
matrix remain tracked in [Forgejo #74](https://git.uibcdf.org/MolI/topomt/issues/74).

## Solid controls, wall contacts and helical passage (2026-12-05)

Ten profiles of five frozen catalog PDBs compare the strict DFND graph and
public `Topography` with the exact all-atom partition of their center hulls.
Counts give free regions and connected hull openings.

| BenchLab unit | Probes (Å) | Verified counts | Geometry checked |
| --- | --- | --- | --- |
| [Solid ball control](../../docs/content/benchlab/synthetic/solid_ball_control/index.md) | 1.0, 1.4 | 27 / 1, 0 / 0 | At 1.4 Å the dry graph retains all 240 full-dimensional tetrahedra and their face adjacency. |
| [Rough surface](../../docs/content/benchlab/synthetic/rough_surface/index.md) | 1.4, 2.2 | 36 / 8, 0 / 0 | Sixteen sampled points between the backing layers belong to different voids at 1.4 Å. The larger probe is fully excluded. |
| [Two hollow spheres across a gap](../../docs/content/benchlab/synthetic/two_voids_gap14/index.md) | 1.4, 2.2 | 3 / 1, 3 / 1 | Both closed interiors stay separate from each other and from the one-mouth gap. |
| [Three-block junction](../../docs/content/benchlab/synthetic/three_body_junction/index.md) | 1.4, 2.2 | 2 / 11, 3 / 3 | The region containing the center makes a certified wall contact with each source block at both probes. Its own opening count drops from ten to one. |
| [Helical tube](../../docs/content/benchlab/synthetic/helical_tube/index.md) | 1.4, 2.2 | 1 / 2, 3 / 3 | Exact end-to-end routes measure 35.02 and 87.93 Å. At 2.2 Å the upper opening splits, with one descendant on a separate pocket. |

Both native backends on `7094e6b` match 1,979 region witnesses and 183
hull-face witnesses each. The public feature ownership and mouth supports
match the independent partitions. The junction contact certificates use
the generator's source labels. Exact nearest-cell inequalities prove that
each reported contact reaches only the expanded sphere of its source atom.

The helical pair uses a local envelope of 384 centers, 244 hull planes,
2,391,444 plane triples and 243,072 cell constraint visits. It reuses the
single exact hull check for the same source, certificate and bounds. The
helical pair takes 620.66 s on one CPU with one native worker and peaks at
452,396 KiB RSS. The other eight profiles take 441.23 s in total. The
[shared run](../shared_development_data.md#dfnd-comparison-checkpoint)
retains the local budget diffs, contact and path certificates, raw graphs,
opening correspondence and stage measurements.

All ten notebooks execute in `MolI_dev@3.14`. The 20 selected profile tests
exercise both native backends, and eleven catalog and reporting tests pass.
Sphinx renders fifteen study pages and serves ten byte-matched PDB and
reference downloads. Full package and interpreter-matrix qualification is
tracked in [Forgejo #74](https://git.uibcdf.org/MolI/topomt/issues/74).

## Narrow passages, wall openings and nesting (2026-12-05)

Twelve profiles of five frozen PDBs compare the strict graph and public
`Topography` to the exact all-atom partition of the full center hull. Counts
give free regions and connected hull openings, in that order.

| BenchLab unit | Probes (Å) | Verified counts | Geometry checked |
| --- | --- | --- | --- |
| [Very narrow tube](../../docs/content/benchlab/synthetic/pathological_thin_tube_r25/index.md) | 0.4, 0.5, 0.7, 1.4 | 1 / 3, 1 / 2, 5 / 0, 0 / 0 | The axis closes near 0.470618 Å. An 18-segment path connects both ends at 0.5 Å. At 1.4 Å the dry graph retains all 113 tetrahedra and their face adjacency. |
| [Gap between two solid balls](../../docs/content/benchlab/synthetic/pathological_two_balls/index.md) | 1.4, 3.8 | 1 / 1, 1 / 1 | Four side contacts reach the same opening across 17 hull planes. The `Pocket` family follows incidence on the joint hull. |
| [Shallow blind well](../../docs/content/benchlab/synthetic/blind_well_d6_r6/index.md) | 1.4, 2.2 | 1 / 1, 2 / 2 | The 6.4 Å axial point reaches the mouth at the smaller radius. At 2.2 Å the two openings belong to separate pockets. |
| [Shell with uneven wall sampling](../../docs/content/benchlab/synthetic/pathological_patchy_sphere/index.md) | 1.4, 2.2 | 1 / 7, 1 / 4 | Four smaller-probe openings close and one splits. All opening representatives lie in the sparsely sampled hemisphere. |
| [Concentric shells](../../docs/content/benchlab/synthetic/nested_spheres/index.md) | 1.4, 2.2 | 2 / 0, 70 / 0 | Matching exact power-cell vertices attributes 69 larger-probe voids to the former intershell region and one to the core. |

On `0bd5e59`, each backend matches 1,365 region witnesses and 79 hull-face
witnesses. Every public feature has the independently matched region and
opening ownership. The evidence concerns the frozen inputs, strict contact
policy and reported probe radii.

The concentric pair extends the local work budget to 398 hull planes,
10,428,396 candidate plane triples and 164,154 power-cell constraint visits.
It checks the hull once and reuses that verified result for the identical
center source, proof and limits. It independently checks the cell availability,
regions and native witnesses at each probe. The pair takes 773.39 s on one CPU
with one DFND worker and peaks at 365,212 KiB RSS. The other ten profiles take
403.50 s in total under the ordinary pilot budgets. The
[shared run](../shared_development_data.md#dfnd-comparison-checkpoint)
retains the bounds, stage measurements, exact receipts, lineage checks and raw
graphs. General validator work remains under [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).

All ten notebooks execute in `MolI_dev@3.14`. The 24 selected profile tests
exercise both backends, and eleven catalog and reporting tests pass. The
Sphinx build renders fifteen study pages and serves ten byte-matched input
and reference downloads. Full package and interpreter-matrix qualification
is tracked in [Forgejo #74](https://git.uibcdf.org/MolI/topomt/issues/74).

## Five cavity and passage controls (2026-12-05)

Twelve profiles on five frozen catalog PDBs compare the strict DFN to the
all-atom power-cell reference on the entire atomic center hull. The counts
are free regions and connected hull openings, in that order.

| BenchLab unit | Probe profiles (Å) | Verified counts | Geometry checked |
| --- | --- | --- | --- |
| [Argon cube](../../docs/content/benchlab/synthetic/argon_cube/index.md) | 1.3, 1.4, 1.4005, 1.4006 | 1 / 0, 1 / 0, 1 / 0, 0 / 0 | The exact nearest-vertex bound places closure between the last two radii. All six tetrahedra survive in the dry graph at 1.4006 Å. |
| [Asymmetric dumbbell](../../docs/content/benchlab/synthetic/asymmetric_dumbbell/index.md) | 1.4, 2.2 | 1 / 0, 2 / 0 | A ten-segment detour crosses the offset throat at 1.4 Å. Both chamber centers remain free and are separated at 2.2 Å. |
| [Shell with unequal openings](../../docs/content/benchlab/synthetic/two_openings_pinhole/index.md) | 1.0, 1.4 | 1 / 2, 1 / 1 | The extra opening at 1.0 Å lies off the small cap axis. The broad exit stays accessible. |
| [Cavity with a solid island](../../docs/content/benchlab/synthetic/void_with_island/index.md) | 1.4, 2.2 | 1 / 0, 1 / 0 | A 20-segment detour bypasses the island at 1.4 Å. At 2.2 Å the cavity persists with all three named positions blocked. |
| [Surface groove](../../docs/content/benchlab/synthetic/surface_groove/index.md) | 1.4, 2.2 | 1 / 1, 1 / 1 | A 16 Å longitudinal route and a short vertical segment reach one upper opening at both radii. |

Python and Rust on `23a6f34` agree with the reference region and opening
partitions. Each backend matches 927 region witnesses and 38 hull-face
witnesses. Each public `Mouth` preserves its source patches and belongs to
the independently matched region. The agreement covers these profiles on
their received binary64 nm geometry.

On one CPU and one DFND worker, proposal plus comparison takes 4.51 to
316.16 s per profile, with 311,304 KiB peak RSS. The island exceeds the pilot
limit of 192 hull faces. Its two completed profiles use a local work envelope
of 244 facets and 2,391,444 candidate plane triples with the original exact
arithmetic and verification. The first admission refusal, run-local limits
patch, per-stage measurements and complete receipts are available in the
[shared run](../shared_development_data.md#dfnd-comparison-checkpoint).
General validator work remains under [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).

All ten notebooks execute in `MolI_dev@3.14`, with peak RSS of 357,924 KiB
for the serial notebook run. The 24 profile tests exercise both backends.
Eleven catalog and reporting tests also pass. Sphinx renders the fifteen
study pages and serves all ten byte-matched PDB and reference downloads.
The full package and Python matrix qualification is tracked in
[Forgejo #74](https://git.uibcdf.org/MolI/topomt/issues/74).

## Five further concavity controls — 2026-12-05

The exact all-atom reference checks ten fixed profiles of five original
catalog PDBs. All profiles use the received binary64 centers, radii, probe
and center hull. The compact table uses counts of free regions and hull
openings in that order.

| BenchLab unit | Probe profiles (Å) | Verified counts | Geometry checked |
| --- | --- | --- | --- |
| [Bent tube](../../docs/content/benchlab/synthetic/curved_tube_120/index.md) | 1.4, 3.0 | 2 / 3, 7 / 2 | At 1.4 Å an all-atom path follows the bend and the chord is blocked. At 3.0 Å the surviving mouths belong to separate pockets. |
| [Parallel plates](../../docs/content/benchlab/synthetic/parallel_plates/index.md) | 0.3, 1.4 | 3 / 65, 21 / 0 | The exact vertical bound certifies the small-probe midplane. Its connected perimeter is one of 63 openings incident to the gap region. |
| [Flattened cavity](../../docs/content/benchlab/synthetic/oblate_void/index.md) | 1.4, 2.2 | 2 / 0, 0 / 0 | The two physically separate voids give way to full exclusion. The dry graph has 1,063 full-dimensional tetrahedra. |
| [Cryptic chamber](../../docs/content/benchlab/synthetic/flask_cryptic/index.md) | 1.0, 1.4 | 2 / 2, 2 / 0 | At 1.0 Å a certified detour reaches the neck mouth. The center remains free in a sealed region at 1.4 Å. |
| [Percolating cavities](../../docs/content/benchlab/synthetic/swiss_cheese_percolating/index.md) | 1.4, 2.2 | 1 / 92, 1 / 6 | All 27 nominal chamber centers belong to the same region at each radius. |

Python and Rust agree with the exact partition on `c4dc521`. Each backend
matches 2,564 region witnesses and 234 hull-face witnesses across the ten
profiles. The public checks follow each opening into its `Mouth` and parent
feature. The serial runs take 20.99 to 154.25 s per complete profile, with
peak RSS at most 336,632 KiB. The 1.4 Å perforated block takes 136.39 s for
verification and comparison, within the 220 CPU-second ceiling for that phase.

Repeated exact segment checks on the same model are cached during verification.
Equality of the complete native graph records permits reuse of their geometric
witness assignment. The public feature checks execute separately. The
[shared bundle](../shared_development_data.md#dfnd-comparison-checkpoint)
retains all exact models, receipts, observations and measured stages.

All ten notebooks execute in `MolI_dev@3.14` after raising the kernel
address-space ceiling to 3,900,000 KiB. Peak notebook RSS is 373,428 KiB.
The 23 selected tests pass, including the dry-cell adjacency check at
2.2 Å. Sphinx renders fifteen study pages and serves ten byte-matched
PDB and reference downloads.

## Toroidal winding and enclosure — 2026-12-05

The [toroidal unit](../../docs/content/benchlab/synthetic/toroidal_void/index.md)
uses the original 240-argon input and its exact 68-plane hull. The independent
reference finds 89 enclosed regions at 0.53 Å and 12 at 1.4 Å. At the smaller
probe, a certified 48-segment circuit surrounds the covered axis in `REG-22`.
The axial coverage certificate checks 128 intervals. At the larger probe,
109 verified vertices of clipped cell slices certify a covered half-plane
through the same axis. This rules out a circuit with nonzero winding around
that axis in the received hull.

Python and Rust on `66468c7` match the full 587 region-witness assignments
across the two probes. Each region becomes one public `Void`. At 0.53 Å
both complete serialized native graphs are byte-identical. A checked
witness partition serves both graphs and each public hierarchy is checked
separately. The 1.4 Å proposal plus comparison takes 61.86 s. At 0.53 Å the
reuse proposal takes 5.83 s and the completed verification and comparison
take 115.17 s. The largest measured RSS is 358,748 KiB. The one-CPU
[shared run](../shared_development_data.md#dfnd-comparison-checkpoint)
retains the attempts that reached their CPU limits and the successful evidence.
The exact verification receipt before and after reusing identical segment
checks is byte-identical.

The five-case regression selection passes 28 tests. Its ten notebooks were
executed in `MolI_dev@3.14`. Sphinx renders all fifteen study pages and the
verification matched all twelve PDB and reference downloads byte for byte.

## One opening across a hull edge — 2026-12-05

The [corner cavity](../../docs/content/benchlab/synthetic/edge_cavity/index.md)
uses the frozen 208-argon block model with an exact 98-plane center hull.
The 1.4 Å profile has one connected region and one opening in a single
hull face. At 1.1 Å a checked three-segment path reaches a shared hull edge
from the same face. The exact reference follows that opening across three
distinct supporting planes. Both backends produce one `Pocket` with one
`Mouth` at each radius and match 16 region and four hull-face witnesses.

With one CPU and one worker, proposal plus comparison takes 50.50 s and
54.57 s for the 1.4 and 1.1 Å checks, with peak RSS at most 341,204 KiB.
The [shared run](../shared_development_data.md#dfnd-comparison-checkpoint)
retains the accepted whole-hull proofs, boundary path and both native graphs.

## One marginal opening closes — 2026-12-05

The [frozen shell](../../docs/content/benchlab/synthetic/marginal_gate_sphere/index.md)
uses 86 equal-radius atoms and the same exact 168-plane hull throughout.
An exact maximum squared distance on the smaller baseline opening gives
an extinction probe of approximately 1.44925443 Å. The checked radius
bracket spans 1.4492 to 1.4493 Å. Only the probe changes between profiles.

| Probe (Å) | Independent regions / openings | Checked public hierarchy |
| ---: | ---: | --- |
| 1.4 | 1 / 2 | Two-mouth `Channel` |
| 1.4492 | 2 / 2 | Two one-mouth pockets |
| 1.4493 | 1 / 1 | One one-mouth pocket |

The region containing the shell center separates from the smaller opening
before that opening closes. The isolated region disappears by 1.4493 Å.
Both backends match 221 native region witnesses and five hull-face witnesses
across the three exact profiles. The first complete comparison takes
115.04 s. The two bracket comparisons, including one shared hull read,
take 208.03 s. Peak RSS is at most 307,664 KiB, using one CPU and one worker.
Seven selected tests pass. Both notebooks execute in `MolI_dev@3.14`, and
the local Sphinx build renders the three pages and both downloads.
The [shared run](../shared_development_data.md#dfnd-comparison-checkpoint)
records the exact threshold, accepted topology and replay instructions.

## Mixed and uniform shell radii — 2026-12-05

The [paired shell study](../../docs/content/benchlab/synthetic/mixed_radii_shell/index.md)
checks the same 68 centers and 132 exact hull planes at 1.4 Å. The original
PDB assigns five element radii from 1.40 to 2.16 Å. The control assigns 1.88 Å
to every center. The complete physical partition has one region containing
the origin in each model. The element radii give four hull openings and the
uniform radii give one. All six axial endpoints are blocked in both models.

Both strict backends on `e433781` match 148 region witnesses and six
hull-face witnesses across the two models. The public hierarchy gives one
four-mouth `Channel` in the mixed shell and one one-mouth `Pocket` in the
uniform shell. The radius assignment accounts for the change in this
fixed geometry.

The serial comparisons take 77.92 s and 66.75 s with peak RSS at most
292,820 KiB. Both notebooks execute in `MolI_dev@3.14`. Five selected tests
pass, and Sphinx renders the three study pages with four verified downloads.
The [shared bundle](../shared_development_data.md#dfnd-comparison-checkpoint)
stores the exact models, complete proofs and comparison outputs.

## Tapered tube axial reach — 2026-12-05

The [tapered tube](../../docs/content/benchlab/synthetic/conical_channel/index.md)
uses the original 48-argon catalog input. The exact all-atom center-hull
reference finds one opening at the wide end at all three probes. The largest
tested axial points that can be reached on a straight segment from that
opening are at $z=10$, 8 and 4 Å for probes of 0.6, 1.4 and 2.4 Å. At 0.6 Å
the point at 14 Å is free in a separate enclosed region. The enclosed
region also exists at 1.4 Å and is absent at 2.4 Å.

Strict DFND on `cb6e073` agrees in Python and Rust. Each backend matches
102 region witnesses and ten hull-face witnesses to the checked partition.
The public result is one wide `Pocket` and one `Void` at 0.6 and 1.4 Å,
and one `Pocket` at 2.4 Å. Each wide mouth attaches to its pocket.

Full comparisons take 22.12 to 32.35 s with one CPU and one worker, and
peak RSS at most 290,584 KiB. Both notebooks execute in fresh
`MolI_dev@3.14` kernels. Eight selected tests pass, and Sphinx renders the
three study pages with byte-identical PDB and reference downloads. The
[shared evidence](../shared_development_data.md#dfnd-comparison-checkpoint)
includes the checked cell proofs, axial segments, and native graphs.

## Packing, branches and same-face openings — 2026-12-05

Six strict profiles cover interstitial gaps, full exclusion, a three-arm
junction and two U-shaped systems. The independent checker verifies the
original center hull and the complete power-cell partition with the exact
received binary64 coordinates, probe and 1.88 Å argon radii. It includes all
atoms in the clearance checks. Floating proposals of supporting planes were
used for some constructions. The checker verifies the resulting cells,
edges and free regions with exact arithmetic.

| BenchLab unit | Probe (Å) | Checked regions / hull openings | Public DFND from both backends |
| --- | ---: | ---: | --- |
| [Argon lattice slab](../../docs/content/benchlab/synthetic/flat_slab/index.md) | 1.4 | 25 / 0 | One `Void` in each of 25 lattice cells |
| Argon lattice slab | 2.2 | 0 / 0 | Empty, with 367 solid tetrahedra and their adjacencies in the dry graph |
| [Three-arm tube junction](../../docs/content/benchlab/synthetic/branched_tube_y/index.md) | 1.4 | 7 / 9 | One three-mouth `Channel` and six one-mouth pockets |
| Three-arm tube junction | 2.4 | 1 / 3 | One three-mouth `Channel` |
| [Catalog U-shaped cut](../../docs/content/benchlab/synthetic/u_channel/index.md) | 1.4 | 2 / 1 | One `Pocket` with a basal mouth and one `Void` |
| [Open U-shaped channel](../../docs/content/benchlab/synthetic/open_u_channel/index.md) | 1.4 | 1 / 2 | One `Channel` with two separate mouths on the upper hull plane |

On `34fa3f0`, each backend matches the independent assignment of 471
native region witnesses and 36 hull-face witnesses. Each public `Mouth`
preserves the corresponding face patches and attaches to the correct
parent feature. In the catalog U, both intended upper entrances are
blocked. The new lattice U retains the intended positive control with two
connected arms and distinct openings on a single plane.

Each full comparison took 13.99 to 81.31 s using one CPU and one DFND worker,
with peak RSS at most 328,760 KiB. The eight notebooks execute in fresh
`MolI_dev@3.14` kernels. The source guard is
`tests/test_benchlab_catalog_topology.py`. The 16 selected tests cover the six
new profiles and the previous well and pore in both backends. They used the
local staged Rust companion and ran serially without the global warmup. Ten
catalog and local-capacity tests passed as well. The local Sphinx build renders
all twelve new pages and serves byte-identical PDB and reference downloads.
The existing atom-label warning is tracked in
[Forgejo #156](https://git.uibcdf.org/MolI/topomt/issues/156).

The [shared bundle](../shared_development_data.md#dfnd-comparison-checkpoint)
retains the exact models, proofs, receipts and raw observations. This
checkpoint qualifies component labels and opening ownership for these six
profiles. General topology and volume verification remain tracked in
[Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).

## Well and pore strict connectivity — 2026-12-04

The [deep well](../../docs/content/benchlab/synthetic/deep_narrow_well/index.md)
and [long pore](../../docs/content/benchlab/synthetic/long_pore/index.md)
use the original 200- and 160-argon catalog inputs with the received
binary64 1.4 Å probe. The complete independent checker includes all atoms
and every plane of each original center hull. It verifies one free region
in each system. The well opens once at the top and the pore opens at both
ends. Their checked axial segments reach the upper hull. The lower axis
point is blocked for the well and joins the upper opening for the pore.

| System | Native region witnesses checked | Native hull-face witnesses checked | Public result |
| --- | ---: | ---: | --- |
| Deep well | 48 | 1 | `Pocket` with one `Mouth` |
| Long pore | 70 | 4 | `Channel` with two `Mouth` children |

The preserved Rust receiving is from `8fe9b8a`. The independent test on
`44d2733` checks the original power inequalities and quadratic owner
comparisons with [exact integer arithmetic](reference_validator_power_cell_construction.md#producerchecker-separation).
The deep-well run reads the saved proposal and completes verification in
27.34 s from startup, including the exact hull check. The long-pore run also
constructs its proposal and completes verification in 41.52 s. With the
witness and axial checks included, wall times are 33.52 and 48.79 s. Both
use one CPU and peak RSS under 160 MiB. The prior 150 CPU-second well run
reached its budget before returning a result.

The two system and two DFND notebooks replay the declared profiles from the
frozen PDBs and portable reference summaries. All four executed in fresh
`MolI_dev@3.14` kernels. The two public profiles pass with both Python and
the staged Rust companion. Sphinx rendered all six study pages using locally
staged extensions from `topomt-dev`. The notebook snapshots omit the existing
atom-label escape warning tracked in [Forgejo #156](https://git.uibcdf.org/MolI/topomt/issues/156).
The
[shared-data checkpoint](../shared_development_data.md#dfnd-comparison-checkpoint)
locates the complete proofs, execution records and initial checkpoints.
Broader exact verification remains tracked in
[Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).

**Strict concavity checks.** The [BenchLab receiving panel](../../docs/content/benchlab/synthetic/strict_concavities.md)
now follows independently checked regions into `Void`, `Pocket` and `Channel`
objects and checks their `Mouth` children. It includes a proper rotation of the
opened shell and an atom-order reversal of the dumbbell. The Python and Rust
backends exercise the same controls in `tests/test_benchlab_strict_concavities.py`.

## An atom at a pocket mouth — 2026-12-04

The [BenchLab unit](../../docs/content/benchlab/synthetic/pocket_intruder/index.md)
receives the frozen `pocket_intruder_open` and `pocket_intruder_sealed` PDBs at
1.4 Å. The sealed input preserves the 81 original centers and assigned radii
exactly and adds one argon center outside the original hull. The v1 reference
bundle retains the received binary64 models, exact layer covers and checked
power-cell proofs for the three open cap sectors. Both hulls have one connected
free region and the open hull has one connected opening across faces (1, 2, 3)
and (2, 3, 5) in PDB serial space. All 160 hull faces of the sealed input are
covered.

The public strict graph and features agree with the reference in Python and
Rust. The [DFND notebook](../../docs/content/benchlab/synthetic/pocket_intruder/dfnd.ipynb)
walks the 39 open and 37 sealed region witnesses into their physical regions.
It follows both open hull-face patches into one `Mouth` owned by the `Pocket`.
The sealed feature is a `Void`. The guard is `tests/test_benchlab_pocket_intruder.py`.
The two notebooks were executed in fresh kernels with Python 3.14 in
`MolI_dev@3.14`. Resource use was limited to one DFND worker and one numerical
thread. Eight selected tests passed. Local Sphinx validation covers the three
pages of this unit with cached documentation dependencies. The observations
concern connectivity and ownership at the declared probe radius. General
topology and volume qualification retain their scope under
[Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).

## Near-planar argon sheet — 2026-12-03

The [sliver sheet unit](../../docs/content/benchlab/synthetic/sliver_sheet/index.md)
uses the frozen 36-argon catalog PDB with a radius of 1.88 Å per atom. Exact
geometric inequalities certify 25 connected regions with an upper and a lower
hull opening each at 0.5 Å. At 1.4 Å, expanded balls exclude the whole center
hull. The certificate uses the grid spacing and height range and is applied
both to the decimal input and to the binary64 geometry received by DFND.

The [executed DFND notebook](../../docs/content/benchlab/synthetic/sliver_sheet/dfnd.ipynb)
uses the original input at both probe radii. At 0.5 Å DFND matches the
reference assignment of 283 local region witnesses and 62 hull-face witnesses.
All 25 public channels retain the corresponding upper and lower `Mouth`.
The 1.4 Å run preserves all 127 solid tetrahedra, source atom supports and
face adjacencies in the dry graph. `tests/test_benchlab_sliver_sheet.py`
also checks the 0.5 Å partition after reversing the PDB rows.

The Python backend also matches both original profiles. Both notebooks were
executed in fresh Python 3.14.10 kernels in `MolI_dev@3.14`, using one numerical
thread and one DFND worker. The Rust run used the staged extension built from
`603711a` against the `963e366` source baseline. The selected pytest
checks and the Sphinx render of the three new pages passed. The render used
documentation dependencies from the local Conda cache. Full-site rendering
and the full suite are deferred to their regular validation checkpoints.
The Python support matrix remains under [Forgejo #74](https://git.uibcdf.org/MolI/topomt/issues/74).

These results concern strict connectivity and public ownership on this finite
hull. The existing reference work under [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41)
covers general topology and volume qualification.

## Return to the synthetic notebooks — 2026-12-03

On `603711a`, the strict `shared_faces` graph and the archived independent
reference agree on the counts of finite free regions and hull openings for
all 19 frozen probe profiles across the six original study units. DFND used
one Rust worker and received the exact coordinates, radii, source atom IDs and
probe from each archived model. The comparison uses the already checked
topology receipts. The counts and their exact model identities are in the
[replay record](corrections/synthetic_topology_return_2026_12_03.json).

The catalog replay also matched the local region-to-face-patch partition in
all 183 profiles. Fresh independent checks matched the whole-hull witness
partitions on seven public profiles from the regular tetrahedron, separated
gates and parallel passages.
In separated gates at 1.4 Å the two sides of B connect to different neighbors,
giving two finite regions where the local-capacity graph joins them.
[Independent checks](corrections/validation.md#native-query-receiving)

Start the notebook review with the
[regular tetrahedron](../../docs/content/benchlab/synthetic/regular_tetrahedron/index.md).
Read its input and the three independent probe controls, then request
`connectivity_policy='shared_faces'` explicitly. The strict query gives one
region with four openings at 1.2 Å, one enclosed region at 1.4 Å and an empty
finite hull at 1.7 Å. Read the openings from
`topography.dfnd.dfn.region_graph['openings']`. The existing DFND notebook
reports exterior links using the `local_capacity` default. The next
comparisons concern the correspondence of individual regions and openings on
the shell and dumbbell cases, followed by independent validation of any
reported volumes or explicit paths on their declared supports.

**2026-12-02.** The strict shared-face query now reaches public Topography.
The [qualification record](corrections/validation.md#native-query-receiving)
covers the complete 183-profile replay, finite networks, the 445-cell mixed
tube and a controlled temporal split/merge. The local-capacity query remains
the historical baseline. New frames require a fresh mesh and checked geometry.
Use the [DFND corrections checkpoint](corrections/README.md) when resuming.
The maintainer selected [two whole proteins for a first molecular pilot](corrections/protein_pilot.md).
It includes matched single-core timings and local OpenCASTp results on the
same atom inventories. Synthetic independent references keep their own scope.

**Forgejo continuation — 2026-11-23:** the
[receiving checkpoint](../forgejo_receiving_2026_11_20.md) supersedes the
blanket pause for internal work. The
[larger-model benchmark](../evidence/reference_validator_larger_systems_v1/README.md)
is complete under [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).
The [matched tube comparison](../../docs/content/benchlab/synthetic/tube_reference_comparison.md)
adds fresh received-input evidence for all six tube profiles. It gives a
baseline for the maintainer's manual inspection of the early synthetic
units. Public physical qualification remains open under
[Forgejo #136](https://git.uibcdf.org/MolI/topomt/issues/136).
GitHub remains unavailable.

## Four-worker analytic assessment — 2026-11-16 UTC

The [bounded pilot](../evidence/reference_validator_four_worker_v1/README.md)
compares three fresh repetitions per mode on the original tetrahedron,
closed-shell and dumbbell 1.4 Å Models, in rotated serial/two/four-worker order.
Twenty-five existing controls also pass with four workers. All 80 scientific
commands preserve every mathematical field and total/per-region precision
request, including fresh shared serial reading. Actual large-case task workers
and sampled niceness 10 are retained; earlier inputs/evidence are unchanged.

The preregistered closed-shell expansion gate passes: four-worker median
82.919 s vs two-worker 87.453 s (5.18% less elapsed), with separated observed
ranges. The selected dumbbell extension gives 107.771 vs 119.029 s (9.46%).
The small tetrahedron is fastest in direct serial. These are three repetitions
on two larger fixed inputs at lower scheduling priority, not universal scaling
or proof of zero impact on other users. Serial remains the default; four
workers are an explicit option at this tested analytic scope after host checks.

This qualifies selected analytic verification, not a full nineteen-profile
four-worker run, source construction, four-worker failure/resume, native
#181/#180/#184/#188 correction or broader S8/P6/P7/public/installed admission.
S1/S3/S5, canonical #76/#60 and full-suite/platform #16 retain their gates.

## Expanded original verification panel — 2026-11-16 UTC

The [new receiving](../evidence/reference_validator_analytic_panel_v1/README.md)
qualifies complete saved-proof verification for all nineteen original numerical
profiles and twenty-five analytic controls in direct serial/two-worker modes.
Every mathematical field and original total/per-region precision request is
preserved. Each profile receives a further fresh producer-free serial read
shared by all its configurations; all 136 commands pass. The small tetrahedron
1.4 Å profile has three fresh repetitions per mode; larger profiles have one
observation per mode and acquire no general/repeatable scaling claim.

This extends analytic verification, not proposal generation or nineteen-profile
source-construction/resume admission. S6/S7 pause/recovery retain their earlier
three-Model source scopes. Four workers, remaining S1/S3/S5, broader S8/P6/P7,
canonical native #76/#60 and installed/platform #16 keep their gates. Native
#181/#180/#184/#188 and all older evidence are unchanged. Serial is the default.

## Checkpoint-size reliability — 2026-11-15

The [storage contract](reference_validator_storage.md) and
[receiving](../evidence/reference_validator_storage_v1/README.md) resolve the
S2/S6 size/preflight follow-up through six saved routes. All data and manifest
records now fit the same 16 MiB reader limit before a directory is created.
Boundary/excess controls preserve the last checkpoint; fresh readers check the
retained bundles without producers/scientific packages. Source-bound resume
still requires the recorded executable/runtime. Historical nineteen-profile
precision and S6/S7 evidence retain their scopes. No native finding, full parallel
panel, S8/P6/P7 or installed/platform gate is resolved by this persistence repair.

## Analytic integration with bounded workers — 2026-11-15 UTC

The [S7 receiving](../evidence/reference_validator_parallel_edge_v1/README.md)
compares direct serial/two-worker canonical analytic verification on 25 controls
and the original tetrahedron, closed shell and dumbbell at 1.4 Å. Paused work is
reconstructed in a fresh process; final results equal the original mathematical
receipts and a further serial read. The domain, atoms/probe, source inputs,
region assignment and requested precision are unchanged. Partial arithmetic has
no global enclosure. Full parallel-panel/four-worker and broader admission remain
open under #76; native/public #60/#181/#180/#184/#188 and installed #16 keep their
separate scopes. No new geometry/protein/provider phase is selected.

## Resumable reference construction — 2026-11-15 UTC

The [source-work receiving](../evidence/reference_validator_parallel_resume_v1/README.md)
adds bounded one/two-worker interruption, checked task persistence and independent
fresh-process resume on three existing original 1.4 Å Models. Complete final
proofs match the original topology certificates and pass the separate saved
reader. Partial work has no global region count. Four workers, the complete
parallel panel and S7 analytic integration remain unqualified. This changes
execution/recovery, not the original geometry, nineteen-profile serial volume
results or native DFND/public policy. Use the
[performance plan](reference_validator_performance_plan.md) and active validator
checkpoint for current scope; #76/#60/#181 retain their scientific owners.

## Original topology and requested volume precision — 2026-11-15 UTC

The [active validator checkpoint](reference_validator_checkpoint.md) records
**19/19 original profiles with complete topology and satisfied k=24 volume
requests**: thirteen positive profiles/sixteen regions and six exact-zero
profiles. Total and every region meet the unchanged absolute AND relative
requirements. Exact-cut analytic edge integration replaces the unresolved
precision disposition of the earlier box/range constructions, whose raw
certificates and results remain historical evidence.

The [receiving](../evidence/reference_validator_edge_volume_v1/README.md)
retains independent checking, a portable capsule, sixteen boundary controls
through k=32, nine region controls and one-CPU resource measurements. Dumbbell
still has 3/2/0 regions: its small boundary regions are counted and integrated.
All original named references, inputs and 355 frozen files remain intact.

Next under #76/#60: qualify common canonical-unit native receiving and hand
whole-carrier evidence to #181's physical qualification/public decision.
Two additional actual-vdW Models already exclude four submitted native carriers;
that receiving does not assert exact equality for all original/native inputs.
The eight-stage performance plan, broader P6/P7 and public/installed #16 remain
partial. Native #181/#180/#184/#188 are unchanged. No new geometry, protein or
provider phase is selected. Older counts and next steps below are historical;
use this section and the active checkpoint for the current gate.

## Next validator work — 2026-11-14

The [reviewed improvement workplan](reference_validator_improvement_workplan.md)
now gives the executable sequence under #76: proof/trust controls, verified
power-cell resume, remaining shell/dumbbell receiving, certified region-volume
integration/precision and mapped DFND comparison. The first original family
after the resume gate is `closed_shell`; small integration controls may proceed
after the proof review, serially. The existing nine complete topology profiles
and all native finding dispositions are unchanged. This is a work selection,
not delivery of those improvements, another geometry or a protein/provider run.

## Complete original wide-tube reference family — 2026-11-14

The [exact reference continuation](reference_validator_power_cell_construction.md)
now receives all three unchanged 77-atom wide-tube Models: **1/1/0 complete
free regions and 2/2/0 free hull patches** at 1.4/2.5/5 Å. Each positive
profile has a checked 26-point hull-end path within its single free region;
the negative proof gives exact zero free volume in the finite hull. End-face
partitions agree with the earlier independent references by source atom IDs,
with no free wall faces. This adds a complete region inventory without fixing
native #184 numerical availability or #181 public physical qualification.

The [family summary](../evidence/reference_validator_power_cells_wide_v1/family_summary.json)
separates `38f5a86` fresh geometry/verification (183.539 wall / 178.553 CPU
seconds) from `9c79ad7` saved-proof/reprobe/query receiving (323.540 summed
worker wall / 320.410 CPU seconds). All four workers run sequentially, one
CPU/thread and 2 GiB each, maximum RSS 38,160 KiB; no sampled memory pressure.
Original artifacts and native implementations remain unchanged.

Nine of nineteen original profiles now have complete topology. Next under
#76: the remaining ten profiles and certified nonempty per-region precision;
#181 remains the first native consumer, with #180/#184/#188 unchanged.
The ordinary-Delaunay grid is still a complementary proposal. No new geometry,
protein/provider phase or public promotion follows from this receiving.

## Complete original narrow-tube reference family — 2026-11-14

The [exact reference continuation](reference_validator_power_cell_construction.md)
now receives all three original narrow probes: **1/1/0 complete free regions
and 2/2/0 free hull patches** at 1.2/1.4/2.5 Å. Each positive profile has a
checked 28-point path between the original interior anchors; the 1.4 Å origin
is blocked. The negative proof gives exact zero total probe-center volume in
the finite hull, independently agreeing with the earlier conservative cover.

`d73477c` checks the original `fd3eeb7` cell geometry and exact equality of all
power inequalities, then reclassifies and independently checks 1.2/2.5 Å. It
preserves atoms, source/frame/domain, original scientific artifacts and the
earlier 1.4 Å receiving. The [structured family summary](../evidence/reference_validator_power_cells_v4/family_summary.json)
links each Model/proof/query/phase and its actual producer/resource scope.
The two new sequential workers take 203.362 wall / 194.109 CPU seconds in
total, maximum RSS 36,020 KiB, one CPU/thread and 2 GiB per worker. Earlier
cell construction and 1.4 Å replay costs remain separate.

At that delivery, six of nineteen original profiles have complete topology.
Next at that checkpoint under #76: the remaining thirteen profiles and certified
nonempty region-assigned precision. Native/public carrier qualification remains #181,
with #180/#184/#188 retaining their scopes. The ordinary-Delaunay grid is
still a complementary proposal. No protein/provider phase or native promotion.

## Narrow-tube complete physical reference — 2026-11-14

The [exact reference continuation](reference_validator_power_cell_construction.md)
now receives the original 81-atom narrow tube at 1.4 Å with a complete single
free region and two free hull patches. A checked 28-point path connects the
earlier interior anchors despite a blocked origin. `fd3eeb7` constructs and
verifies the proof; `92679fc` completes explicitly saved-proof reading and one
detached anchor batch without claiming new construction. The latter costs
68.683 wall / 66.497 CPU seconds, peak RSS 34,144 KiB, one CPU/thread and 2 GiB.
The earlier repeated-query CPU stop remains separate historical evidence.

The [completed receipt](../evidence/reference_validator_power_cells_v3/receiving/receipt.json)
binds all saved inputs/proofs/queries and phase/resource evidence. Next under
#76 at that delivery: the other frozen narrow profiles and wider topology receiving, plus
certified region-assigned precision. Native #181 and #180/#184/#188 retain their
scopes; the ordinary-Delaunay grid remains a complementary proposal. No new
geometry, protein/provider phase, morphological promotion or original artifact
change is selected by this receiving.

## Exact multi-ball reference construction — 2026-11-14 UTC

The [power-cell reference](reference_validator_power_cell_construction.md)
implements complete free-region and finite-domain boundary-patch enumeration,
with all-atom independent checking, recoverable supports and anchor path/
separation proofs. The [current validator checkpoint](reference_validator_checkpoint.md)
separates source tests, the frozen small-control protocol and actual retained
receiving. This is a developer reference route; P1/P4 per-region precision,
full P5 and native #181 remain open. The maintainer's complementary tetrahedral
grid proposal is recorded with its all-atom/whole-link/coverage obligations;
it has not been implemented. Earlier measured panel bytes and results remain
historical at their original sources, without retroactive qualification.

Source `bb308ba` now retains all twenty pilot profiles: seventeen analytic
controls plus complete original tetrahedron inventories at 1.2/1.4/1.7 Å
(`1/1/0` regions, `4/0/0` free hull patches). Execution takes 1.764 seconds,
peak RSS 23,800 KiB, one CPU/thread and 2 GiB. The separate narrow 1.4 Å
attempt stops under its initial resource envelope without a certificate and
retains unknown counts. Profile/rebudget that route under #76 before expanding
the exact topology receiving; per-region precision remains a separate gate.

## Validator observations/resources on all six systems — 2026-11-13 UTC

The [public BenchLab report](../../docs/content/benchlab/synthetic/reference_validator_report.md)
and [source checkpoint](reference_validator_six_case_checkpoint.md) retain
all nineteen original probe profiles at producer `2b21cb2`: 164.953 wall seconds,
164.602 summed worker CPU seconds and maximum worker RSS 56.59 MiB, sequentially
on one CPU. The archive includes exact models/proofs/checker and measurements.
One profile has a complete global count (tetrahedron 1.7 Å, zero); eighteen
remain unknown under the current routes. Fixed-ray counts are not aperture
counts. Full mixed-region construction/per-region precision and native #181
remain open; earlier evidence and all 355 original files are preserved.

## Hull domains in physical point/path checks — 2026-11-13 UTC

The [steric integration](reference_validator_hull_sterics_checkpoint.md) now
retains a verified original center hull with every atom/radius and probe in
the physical Model. Exact point and whole-segment proofs preserve strict
contact; broad whole-domain bounds remain unknown unless a complete sufficient
proof succeeds. Source `833a774` retains the ten-profile, forty-control pilot:
35 proofs accepted and five invalid candidates explicitly rejected. The tube's
15-waypoint interior path is free at 1.2/1.4 Å against all atoms; the original
exterior tails are not admitted as a finite-hull path. 240 selected tests pass,
including every new saved profile. General mixed-region enumeration and #181's
native-carrier qualification remain separate.

## Checked hull geometry and six-source receiving — 2026-11-13 UTC

Source `2b6985b` adds [exact hull equality and closed box clipping](reference_validator_hull_checkpoint.md).
Three retained analytic hulls and six clips preserve empty/lower-dimensional/
positive-volume distinctions. No probe-free quantity is inferred from them.
The maintainer selects local execution without Slurm for the present phase.
Source `9a276cd` now retains all six original hulls, independently checked after
saving, with one CPU and individual 2 GiB/30 CPU-second/40 wall-second ceilings.
The whole batch takes 90.94 seconds with peak child RSS 56,816 KiB. The former
failed allocation remains history, not a current blocker. Steric Model and
complete free-region integration remain next; no native finding changes.
The [current checkpoint](reference_validator_checkpoint.md) retains source and
scope; all 355 original case files remain unchanged.

## Certified total-volume precision controls — 2026-11-13 UTC

Source `580f1c0` adds an [analytic precision tranche](reference_validator_precision_feasibility.md)
for strictly contained singleton/pair ball clusters. Twenty ladder profiles meet
both absolute/relative k=8/16/24/32 targets; exact empty-obstacle volume and two
deliberate unresolved controls preserve their distinct outcomes. This does not
qualify the six-case hulls, per-region precision or native #181. All prior
artifacts/findings remain unchanged. See the [current validator checkpoint](reference_validator_checkpoint.md)
for source, resources, actual receiving and the remaining general geometry gate.

## Exact connected-region controls — 2026-11-13 UTC

Source `0aac0c0` adds a [bounded P1 completeness construction](reference_validator_p1_feasibility.md)
for one ball clipped by an axis box: thirteen saved/read-back controls include
eight tiny corner regions and the one/two/two exact throat transition. No
multi-ball model is admitted by that route. General geometry/precision gates,
all earlier six-case artifacts and native/finding dispositions retain their
scopes. The [validator checkpoint](reference_validator_checkpoint.md) owns the
current achieved/pending split; this does not start another BenchLab family.

## Validator inputs and operational contracts — 2026-11-13 UTC

Source `997f69b` adds direct sphere-array inputs, checked run/checkpoint records
and bounded same-kernel resume under #76. The
[current checkpoint](reference_validator_checkpoint.md) records a nine-state
tetrahedron chain whose final certificate equals the uninterrupted control,
with preserved earlier facts and nested exact bounds. The bounded P0 contracts
are source-delivered; P1 geometry feasibility and P4 precision remain next gates.
Original case evidence and all native/finding dispositions retain their scope.

## First exact-validator implementation — 2026-11-13 UTC

Source `3b75f59` implements the first P0 model/checker tranche under #76.
The [source checkpoint](reference_validator_checkpoint.md) retains ten actual
tetrahedron proofs: partial volume enclosures, full 1.7 Å exclusion with 121
covered cells, two free points and four entire 1.2 Å face-access segments.
The original case evidence is unchanged. P0 remains partial; general free-region
enumeration, other hulls and high-precision integration still require P1/P4.
No native or comparative-finding disposition changes, and #181's tube question
remains open. Continue through the checkpoint's finite remaining gates.

## Reference-validator implementation planning — 2026-11-12

The maintainer selects the
[detailed implementation plan](physical_reference_validator_implementation.md)
under #76, with #181 as first consumer. Immediate stages P0/P1 define exact
models/certificates and prove feasibility of a complete local/global geometric
construction before extensive native implementation. Precision takes priority
over runtime; high-precision integration is not tied to grid spacing alone.

The [planning inventory](../evidence/reference_validator_planning_inventory_v1.json)
checks six original inputs/19 profiles and all 355 frozen files unchanged.
It also records source/tool discovery, not numerical qualification. No new
validator model, hull/topology certificate, backend execution or native fix is
claimed. Existing boundary/physical/interpretation issues and synthetic-first
scope remain; the next source tranche is P0 tests and the minimal checker.

## Independent reference-validator review — 2026-11-12

The maintainer selects a precision-first assessment of connected probe-habitable
volume validation before further native qualification. The
[critical design and implementation gates](physical_reference_validator_plan.md)
remain owned by #76, with #181 as first consumer and the unchanged six-case
panel as initial controls. The bounded second review admits detailed planning
with an early construction-feasibility gate. Adaptive subdivision needs rigorous
arithmetic, independent checking and a qualified local/global topology
construction before claiming exhaustive components; volume bounds and anchor
paths alone are partial delivery. Compare native morphology and reference
connected regions under distinct obligations. Rust/CPU execution and later
bounded parallelism/GPU evaluation are choices, not scientific guarantees.

This is a design review, not new reference receiving or a native fix. Preserve
the current #180/#181/#184/#188 dispositions, original inputs/evidence and
synthetic-first scope. No new geometry/provider run or protein phase follows.

## Joint review and local-candidate diagnosis — 2026-11-12

The [six-case disposition](../../docs/content/benchlab/synthetic/six_case_review.md)
now receives 19 actual public profiles at `1510e007d96da8a3c569f626a1b263fb59a54533`.
All existing public support/partition/relation checks pass; 355 original
non-Markdown case/download files remain unchanged. Full observations, source
and dependency/native identities, point diagnosis and resources are retained in
`docs/content/benchlab/synthetic/artifacts/six_case_review_v1/`.

The narrow 2.5 Å and wide 5 Å stored resident centers recompute locally but are
blocked by nonlocal atoms. This explains those point observations; complete
exclusion still comes from independent covers. Public physical qualification
remains #181, the next scientific implementation decision. Keep #180/#184
boundary availability, #188 five-domain interpretation and wider #60/#76/#16
open. The joint review is a bounded disposition, not correction of those gates.
No native operator/promotion, new geometry/provider, protein phase or installed
qualification follows. Original references, notebooks and hosted/download
receipts keep their scopes; current review-source publication is separate.

## Dumbbell delivered; joint review next — 2026-11-11

Unit establishment #186 is complete. Hosted run 42981097024 serves source
785b0848af09a5a62914a43f95119f10f9a52e93; four case pages and the exact 430-file
ZIP were received after successful local/outside fresh kernels. See
`devguide/archive/benchlab_dumbbell.md` and `devguide/evidence/dumbbell_public_v1.json`.
The next selected phase is #187's joint review, now unblocked. Keep scientific
#180/#181/#184/#76 and specific interpretation #188 open. The independent
reference certifies connected/separated named anchors and whole-hull exclusion;
it does not count every physical region or certify every native motif/class.
Earlier selection/protocol statements below retain their historical scopes.

## Selected dumbbell unit — 2026-11-11

The maintainer explicitly selects the existing symmetric `dumbbell` under #186,
then a later joint six-case review under #187. This supersedes the earlier
resolve-tubes-first scheduling rule; it does not qualify their unresolved
#180/#181/#184/#76 profiles. Freeze the 94-ball input and independent
communication/enclosure/separation/exclusion references before actual native
receiving, and keep reference barriers distinct from the native finite hull.
Deliver separate system/DFND readers and a complete tested download, preserving
all earlier units. The joint review follows this establishment and has its own
issue/report. No original provider/server, protein or other new case is selected.


## Selected wide/sparse companion — 2026-11-10

The maintainer explicitly selects `straight_tube_wide_sparse` under #183 after
the #182 naming migration. Freeze the existing full-precision 77-ball model and
three controls (1.4/2.5/5 Å) before new native observation. Reuse complete
independent axis/path, finite-hull and wall/end/seam checks; retain bounded
failures as unresolved. Deliver separate system/native notebooks and a complete
download. The narrow/dense model and #180/#181 remain open and unchanged.
Both radius and sampling change between these companions; this comparison
does not isolate either parameter or close broader #76/#16 qualification.
This user-selected companion refines the earlier one-tube-only continuation.

The wide unit is established under #183, with two executed source-bound readers,
a byte-verified portable download and hosted run 42970866204. See
`devguide/evidence/wide_tube_public_v1.json` and the archived establishment report.
Its independent axis/two-end/exclusion references remain separate from native
qualification.
At 1.4 Å native global patches and Channel contacts resolve; other associations
remain unknown. At 2.5 Å physical ordering is numerically unresolved (#184),
and at 5 Å budget/local-public questions recur under #180/#181. The first metadata
serialization attempt is retained; #185 corrects new capture metadata without
rewriting earlier evidence. Both tubes remain scientific development inputs.

## Active straight-tube study — 2026-11-10

After the finite three-case disposition, the maintainer selects the next tube
unit under [#178](https://github.com/uibcdf/topomt/issues/178). Canonical sources
are [straight_tube_narrow_dense](../../docs/content/benchlab/synthetic/straight_tube_narrow_dense/index.md),
with independent `system.ipynb` and actual-public `dfnd.ipynb`. Full-precision
81-ball inputs and protocols precede new native receiving. Independent complete
segment/tail certificates establish a bent route at 1.2/1.4 Å; separate complete
wall/end/seam certificates establish two physical patches. A conservative
all-atom bound excludes every finite-hull center at 2.5 Å.

The initial source b07a20e is **not qualified on this tube**: physical hull
arrangements exhaust their budget (#180), the selected 1.4 Å graph skeleton
collides, and local/public candidates survive the independently covered 2.5 Å
carrier (#181, needs_review). Actual observations and initial failed reference
attempts remain retained; strict expected-failure targets keep unresolved
questions visible. General physical paths remain #76. Stay on this input before
another geometry; comparisons need their own eligible model/protocol. Earlier
three-case qualification and #151/#75 resolutions retain their narrower scopes.
This current selection supersedes dated instructions below that deferred the tube.

## Current three-case disposition — 2026-11-10

The [finite acceptance ledger](../../docs/content/benchlab/synthetic/three_case_disposition.md)
records sufficient evidence for the selected questions on the tetrahedron,
closed shell and opened shell. Physical patches/path associations (#151) and
conditional volume precision (#75) are source-resolved, with archived reports
and fully reconciled finding history. The small shell has 13 independently
verified origin-connected patches; both shells have 0.005 Å access/enclosure
brackets. Actual public support/dry/coast/depth receiving covers 16 queries.
The [current v2 readers](../../docs/content/benchlab/synthetic/index.md#run-the-public-reader-notebooks)
run public receiving, reference replay and declared volumes in fresh kernels.

These questions admit the next independently justified synthetic study when
selected; the straight-tube selection is recorded above. Exact
aperture area, optimal global bottleneck, general continuous navigation and
versioned public interchange are not required by the established conclusions
and remain explicitly unavailable. Broader #76/#60/#61, original-comparator
investigations and installed/platform #16 remain open under their own gates.
The [completed coordination history](history/benchlab_improvement_plan_2026_11_10.md)
retains exact hosted/portable receiving and its dated retirement. The material below retains dated earlier checkpoints;
its old pending statements are historical where superseded by this section.

**Source continuation — 2026-11-10:** the bounded physical implementation is
received at `4fc2353`; its five controls and seven former missing-view targets
now pass. See [the implementation record](physical_boundary_implementation.md)
and [resolved report](../archive/dfnd_physical_boundary_refinement.md). Earlier
checkpoint statements below are dated evidence, not current capability status.
The independent small-probe reference now establishes 13 patches, all with
common-origin paths; actual-public receiving agrees. Both shells have verified
0.005 Å origin-access/enclosure brackets, with their narrower source scope in
[the case comparison](../../docs/content/benchlab/synthetic/origin_access_brackets.md).
Wider native paths remain #76; #75 precision is source-resolved in the current disposition above.



## Active direction

**Completed execution (2026-11-10):** the
[archived BenchLab workplan](history/benchlab_improvement_plan_2026_11_10.md)
records the delivered publication/reader/scientific sequence and scoped open
owners. Use the current finite ledger above for new work.

**2026-11-08 refinement:** the maintainer requests deeper study of the existing
three units before adding a tube. Follow [the three-case deepening plan](three_case_deepening.md).
Audit the actual public `Topography` projection, resolve the historical 0.2 Å
wall reference, then study physical mouth/path connectivity, volume accuracy,
native dry structures and robustness. Earlier suggestions below to move next
to a tube are deferred by this decision; initial passing anchors are not the
completion rule. #146 owns the bounded public audit, #148 the 0.2 Å cover;
#75/#76/#60 retain their broader numerical/scientific/public-support gates.

**2026-11-10 review:** the
[three-case assessment and reader-route proposal](../archive/benchlab_three_case_reader_route.md)
confirms the initial controls and reproducibility: seven fresh-kernel notebooks,
95 passing focused tests and seven pending #151 targets; no frozen evidence
changed. The cases remain useful for physical patches/paths, volume references,
public/dry support and bounded robustness studies before adding geometry.
[#175](https://github.com/uibcdf/topomt/issues/175) owns current notebook/web
reading continuity: older notebook conclusions predate delivered certificates
and effective-radius follow-ups. The public URL still serves PocketMT and
returns 404 for BenchLab; deployment remains #18. Review completion does not
close those presentation, scientific or deployment tasks.

Maintain advantages and limitations through the
[comparative-finding lifecycle](../comparative_findings.md) and
[canonical hub](https://github.com/uibcdf/topomt/discussions/154). A fix must
reconcile its current card/index and owning issue/report while preserving the
original observation as history. Manuscript reuse needs a target-specific review;
resolved source-scoped history is not a current general limitation.

The user refined the publication target on 2026-11-07: a
[study and benchmark area](study_zone.md), with one named unit per system,
DFND observations and original third-party comparisons. Case identities use
descriptive names without numbering. The same reviewed sources should serve
documentation integration and a future standalone site. This extends the
existing laboratory rather than creating a second evidence collection.

On 2026-11-07 the user explicitly resumed native DFND development, following a
fresh reading of code/devguide and the MOLE comparison. The working order is
**one synthetic case at a time, then proteins after the synthetic phase**.
This supersedes the previous two-example pause and real-system-first ordering.
The priority is characterization-driven development: an understood case motivates
the next bounded change, followed by regression checks of adopted earlier cases.

The user selected case-by-case native-method development and validation on
2026-10-01. The selected-frame context groundwork is delivered; extending the
public support architecture is no longer the immediate next task. DFND's richer
residence, transit, region, gate, exterior-link and dry-network information is
the object of study. Pocket outputs are one comparison lens.

Each study unit contains Jupyter notebooks that can serve the public documentation,
benchmark compendium and method demonstrations. The current sources live in
`docs/content/benchlab/synthetic/<case>/`; the existing MyST-NB/Sphinx documentation path
renders reviewed outputs with execution off. No separate website deployment or
new provider integration is part of this first slice.

BenchLab is a top-level documentation section, with Synthetic systems and the
planned Molecular systems collection. The initial relocation kept each notebook
as `index.ipynb` with its original versioned artifact directory; #134 below
records the subsequent split of the tetrahedron unit. The 2026-11-07
relocation under #133 preserves scientific cells, reviewed outputs and artifact
bytes; earlier Showcase addresses retain relocation links. Source layout changes
do not constitute another scientific execution or qualification.

### Tetrahedron boundary connectivity — 2026-11-08

Issue #150 freezes the unchanged input and probes under protocol `c85549f`.
The independent certificate proves four disconnected strict-clearance patches
on the atomic-center hull at 1.2 Å. All six shared edges are covered (minimum
margin 0.25 Å); each face has a complete convex-intersection nerve with beta1=1.
There are 32 independently verified subset decisions, minimum decision margin
0.159956427 Å against 1e-6 Å. Four all-atom rays connect the free centroid to
the patches and infinity with minimum clearance 1.359956427 Å. The 1.4 Å
covered-boundary/free-centroid and 1.7 Å no-finite-free-center controls also pass.

Actual raw/public receiving still gives one exterior cluster joining the four
admitted faces, zero native wall faces, native `percolating` and one public
`Percolating` without Mouth children. This follows its discrete contract but
does not count physical hull patches or prove a fully collision-free boundary.
The source clusters whole faces by shared atomic edges without checking a free
crossing of that edge. The [case page](../../docs/content/benchlab/synthetic/regular_tetrahedron/boundary_connectivity.md)
retains the independent proof, reviewed figure and native correspondence; all
161 earlier scientific files remain byte-identical.

Issue #151 separately owns the physical-refinement and Mouth/Percolating
contract decision. It remains open: documenting this limitation does not fix
it. The [acceptance proposal](boundary_connectivity_contract.md) and
[source checkpoint](boundary_contract_checkpoint.md) now retain the initial
failing physical-connectivity regression, using the opened shell one-patch and
covered shell controls. The seven absent candidate observations remain narrowly
marked expected failures, not delivered physical refinement. Do not simply
rename this case Channel or equate triangle area with free aperture area.
Continue on these three cases before the tube/protein phase. #75/#76/#60 retain
their wider gates. Tests cover unit policies, explicit-unit shared checking,
rigid motion/source permutation, damaged witnesses, real public receiving and
unchanged replay of the previous shell certificate. No runtime scientific
kernel, classifier, public API or input model changes in this extension.

### Current sequence and completion rule

1. Re-anchor the regular tetrahedron: independent residence/gate values,
   threshold regimes, exterior contacts, volume definitions and reporting.
2. Retain the sampled closed shell as the sealed negative control for access;
   its certificate proves an origin-containing bounded region, not every cavity
   or an exact empty volume.
3. Study a shell with an opening. Freeze the altered atomic-ball input and an
   independent all-atom access witness before examining DFND. A certified path
   establishes access; exactly one physical mouth requires additional evidence.
   Derive the opening from the frozen shell coordinates and preserve atom
   correspondence: regenerating jitter after deleting atoms changes the wall
   too, even with the same seed.
4. Continue with a tube and two chambers with a neck, then the remaining
   synthetic cases/variants for fragmentation, thresholds, unequal radii,
   degeneracy, dry boundaries, relief and interfaces as their questions arise.

For each case retain a versioned input, reference assumptions, fixed tolerances,
reviewed plots/raw supports, conclusions and meaningful regression guards.
Separate physical topology changes, local-model limitations, numerical defects,
reporting behaviour and unresolved references. An unresolved reference is not a
closed scientific case; a changed catalog expectation requires justification.
Review necessary variants before advancing rather than tuning to one example.

The synthetic phase completes when the selected case inventory and necessary
variants have reviewed dispositions and the claims needed for the protein phase
have passed their explicit gates. A catalog count or an all-green engineering
suite alone does not complete it. Protein annotations/generalization follow
this phase. Optional peer comparisons retain their own input domains and do
not gate progress on the native independent references.

The current 73-entry catalog is the initial inventory to reconcile case by case.
It includes the three surface morphology geometries and a disclosed historical
PDB alias: `pathological_thin_tube` has the same stored coordinates as
`pathological_thin_tube_r25`, with different encoding and preserved bytes.
The new entries have not received a new DFND characterization by registration.
The two adopted public controls use their own distinct frozen inputs. Record
unstudied entries and variants explicitly rather than treating the five initial
study themes as completion of the synthetic catalogue.

### Receiving check at resumption

At source `4229f60facfe64ce15310395e8efb588b43271b5`, the two adopted reference
modules passed **10 tests in 1.92 s** in the shared Python 3.14.10 workspace
with Pytest Receptor. Actual PyUnitWizard imports provide QuantityRecord; no
installation or historical temporary-prefix workaround was needed. This checks
the existing analytic/input/notebook guards without rerunning notebooks or
providers, overwriting frozen observations, or changing the engine. It does
not qualify new cases, volume precision, all synthetic cases or proteins.

## Delivered first case

### Opened-shell boundary connectivity — 2026-11-08

#149 fixes the observable as connected strict-clearance probe-center patches
on the unchanged 66-ball atomic-center hull at probe 1.4 Å. All other 127
hull faces, including the selected face boundary, have a complete 193-leaf
convex-ball cover. On parent-ID face [6,7,8], the ball/triangle intersections
are compact convex sets. Positive point witnesses and negative convex-weight/
separating-direction lower bounds decide all 66 single sets, 91 pairs among
the 14 active sets and 24 necessary triples. No solver status is accepted as
proof; the independent checker invokes neither DFND nor an optimizer.

The verified nerve has 14 vertices, 31 edges, 24 triangles and boundary-two
rank 17 over F2; beta1=1. Closed-convex nerve equivalence plus planar complement
duality and the blocked triangle boundary establish exactly one free patch.
The retained +Y ray crosses it with minimum all-atom clearance 1.819726044 Å.
Minimum cover/intersection margins are 0.007968988/0.027267560 Å against the
declared 1e-6 Å requirement. These are floating-point safety margins, not a
formal interval-arithmetic proof. The sources/hypotheses are explicit in the
public case extension and protocol.

Protocol `7f6c0ff` precedes recorded certificate capture. Historical native
counts and preflight were already known; this is retrospective characterization.
All 155 earlier scientific files retain their hashes. Current public receiving
gives one Pocket and one Mouth on the certified face. This validates that
count/localization for this input/probe/hull convention, not an intrinsic
biological mouth definition, its geometric triangle as a free area, its local
gate as an all-atom bottleneck, other probes or every graph path.

`devtools/verify_opening_connectivity.py` checks the complete certificate; it
shares the explicit-unit convex triangle-cover checker extracted from the
closed-shell verifier. The old closed-shell verification remains identical.
Guards reject incomplete/false witnesses and preserve results under unit policy,
rigid motion and source atom permutation. The native engine/classifier/API
and all earlier data remain unchanged. Continue boundary/path controls on the
same three systems, then the declared #75 volume work; #76/#60 remain open.

### Three-case public receiving and 0.2 Å reference — 2026-11-08

Under the new deepening priority, #146 follows the actual public dispatcher on
the three unchanged atomic inputs. MolSysMT receives dummy topology from PDB,
then restores full-precision JSON coordinates; every vdW radius is checked
against the explicit frozen array. The opening selects parent atoms 6–71 from
the parent input. The received geometry/radii/map, catalog refinements, actual
Python classes, type/shape/dimensionality filters, Mouth relations, contextual
support identity, reporting suppression and valid empty outputs are guarded
under nm/ps and pm/fs policies. These controls use no mocked native engine.

The public results are `Percolating`/`Void`/empty for the tetrahedron;
`Channel` with ten `Mouth` children / `Void` / empty for the closed shell; and
`Pocket` with one `Mouth` / `Void` / empty for the opening. A public Mouth is
currently a discrete native contact cluster, not an independently validated
physical opening. Dry components remain under `topography.dfnd`; their public
convexity/interface promotion is not implemented. Complete neutral support and
classification provenance adoption remain #60.

#147 repairs three missing native length digesters discovered by real public
receiving, including argument-specific errors for invalid inputs. Explicit
quantities and finite nonnegative domains are checked without suppressing
missing-digester warnings. Legacy bare-number angstrom conversion and native
deprecation remain observable; no physical query or scientific kernel changes.

#148 strengthens the historical 0.2 Å closed-shell reference independently:
140 hull faces have a complete dyadic subdivision cover of 1037 leaf triangles.
Each leaf lies inside one original atom ball expanded by the probe, with
minimum vertex safety margin 0.000051742 Å against a 0.000001 Å requirement.
Convexity covers each full leaf; complete prefix-free four-way trees certify
the whole wall. The origin remains strictly interior and free. This resolves
origin enclosure at that probe, consistent with the existing native/public
Void. It does not establish an exact global cavity count or volume. The new
offline verifier never imports/calls DFND and rejects incomplete/wrong covers.

Protocol commit `3206fc6` precedes recorded public receiving and the retained
wall certificate; initial receiving tests, geometric preflight and historical
native labels were already known. This is retrospective characterization,
not blind validation. All 145 earlier scientific artifacts/notebooks retain
their protocol hashes. New case-local public pages/records and the independent
wall certificate extend rather than overwrite them. The original weaker bounds
and their inconclusive notebook outputs remain accurate historical records.

Next work stays on physical mouth-patch connectivity and compatible continuous
paths, then the tetrahedron analytic volume and #75 uncertainty/convergence
contract. Consult the deepening plan for explicit acceptance evidence. The tube,
other geometries and proteins remain deferred; #75/#76/#60 stay open.

### Effective-radius follow-up — 2026-11-08

Under #143, the [public input-model follow-up](../../docs/content/benchlab/synthetic/regular_tetrahedron/atomic_models.md)
resolves the GHECOM/CAVER assignments that were unknown at #141's checkpoint.
The four-row protocol and original-reader Java caller were committed at
`6808516` before execution; all 91 earlier notebook/data files retain their hashes.

Original GHECOM assigns 1.87 Å to all four DUM/C atoms, and original CAVER's
default reader assigns 1.70 Å. A separate variant changes only the name fields
from `C   ` to ` C  `; neither numerical assignment changes. GHECOM's included
table uses a 1.87 Å generic fallback even though an illustrative code comment
shows an older 1.50 Å value. Raw export, actual table and executable, rather
than that comment, establish the assignment. CAVER's default public-reader
constructor and flag were verified in original bytecode and invoked directly;
no tunnel calculation or copied radius logic is part of its audit.

These input models have different independent tetrahedron regimes. With GHECOM's
1.87 Å balls and rounded PDB coordinates, face clearance is 1.190229 Å and
residence clearance 1.375863 Å: a 1.2 Å ball fits inside but not through a face;
1.4 Å does not fit inside the finite cell. With CAVER's 1.70 Å assignment the
rounded-reference clearances are 1.360229/1.545863 Å, matching the earlier
nonmarginal native regimes. These are independent ball-model implications,
not detector predictions, new accepted cavities or proof of operator equality.

`artifacts/radius_audit_v1/` retains the protocol, separate aligned PDB,
quantity-aware report, original-reader capsules and receipts. The ordinary
engine-free guards verify raw radii/coordinates under nm/ps and pm/fs policies.
The original-reader run used one OS CPU, serial commands, 4 GiB address-space
ceiling and a 128 MiB Java heap; measured peak process RSS was about 151 MiB.
Neither frozen comparison notebook nor its original observations are rewritten.

The first audit receiver failed on GHECOM's nonnumeric REMARK metadata after
the original program successfully wrote its radius export. That attempt is
retained; [MolSysMT #654](https://github.com/uibcdf/molsysmt/issues/654) owns the
compatibility/diagnostic question. The corrected receiver reuses TopoMT's existing
provider-point reader for the geometric export and MolSysMT for standard input
coordinates. No sibling or original scientific code changed. #75/#76, #223,
installed/full-matrix gates and the next certified-shell study remain separate.

### Original comparison stage — 2026-11-08

Issue #141 adds `comparisons.ipynb`, executed in a fresh Python 3.14 kernel from
retained evidence, with two reviewed figures. It verifies input/model/protocol
hashes, reconstructs accepted outputs through the public source-bound readers
and inspects failed originals without engines, servers or overwriting artifacts.
All earlier system/native/historical notebook and evidence bytes remain unchanged.

The fourteen-row original protocol was committed at `59bc96c` before new detector
execution. Native radii 1.7 Å differ from original pyKVFinder fallback 1.66 Å and
maintained MOLE default 1.61 Å. PDB rounding crosses 1.4 Å face clearance for the
1.66 Å atomic-ball model; this independent implication is not a detector prediction.
Effective GHECOM/CAVER DUM assignments remain unknown rather than assumed equal.

GHECOM completes empty at defaults; its 0.4 Å-grid control reports one region
(263 points) at small probe 1.2 Å and zero at 1.4/1.7 Å. pyKVFinder completes
empty at defaults, but all three zero-cutoff controls export inconsistent
descriptor/grid labels. CAVER logs an origin/shell failure and missing tunnels;
MOLE reads four atoms then fails with a null reference. Their later controls are
skipped after failed standards, with no invented cavity/channel counts. P2Rank
is not selected for this dummy nonprotein system. Historical first-four/CASTp
observations are read separately; no CASTp job is polled or submitted.

A separately declared diagnostic (`a8065a7`) changes only pyKVFinder's volume
cutoff to one 0.2 Å voxel. All three runs then complete with one region, including
substantial support outside the atomic-centre hull. This supports cutoff
dependence and demonstrates why an original cavity label does not identify the
same finite-cell object as DFND. No count, volume or performance ranking follows.
The first driver attempt and its erroneous control stopping are preserved as
history; the corrected full planned set is explicit. #142 fixes the observed
invalid-result completed-receipt defect with analytical workflow regressions.

`artifacts/comparisons_v1/` retains all protocols, actual submitted PDBs,
original/failed bundles, source-bound receipts, diagnostic history, figures and
quantity-aware report. The case-specific serial reproduction tool accepts local
engine paths only and refuses to overwrite a result directory. Measured driver
peak RSS is below 268 MiB with a single OS CPU; brief overlap of the two bounded
drivers prevents interpreting their wall times as serial performance evidence.

The study/reference selection passes 26 cases, including source-bound engine-free
recovery under nm/ps and pm/fs policies. It does not modify a DFND scientific
kernel or complete #75/#76, the synthetic panel, installed delivery or proteins.
The next native unit remains the certified shell and its opening, following the
case-by-case reference gates above; unknown peer assignments do not supply new
independent truth or require tuning native geometry to a peer count.

Follow-up on 2026-11-08: after explicit maintainer authorization, the pyKVFinder
zero-cutoff reproduction and separately declared diagnostic were published as
[upstream #223](https://github.com/LBC-LNBio/pyKVFinder/issues/223). Exact posted
title/body were read back and verified. This hands off the suspected original
limitation; it does not claim an upstream fix or change the frozen comparison
artifacts, source kernel or the next native study.

### Split system and native study — 2026-11-07

The tetrahedron now has a short `index.md`, independent `system.ipynb` and native
`dfnd.ipynb`. They execute in separate fresh Python 3.14 kernels and share only
frozen input/reference files. Five system and ten native code cells execute
successfully, with two figures each. Independent/reference assertions, the three
nonmarginal probes, 81-point sweep and a reporting-filter control pass. The latter
retains a one-node raw void while `min_size=2` hides its compatibility projection.

New records and standalone figures live in `artifacts/native_study_v1/` within
the case directory. The historical combined notebook is retained byte-for-byte
as `historical.ipynb`, together with its unchanged original artifacts. A new
comparison notebook was pending at that increment; #141 adds the stage below.
No original provider or server was executed by #134. The following historical paragraphs
retain their earlier producer/evidence scope rather than describing a new run.

`regular_tetrahedron.ipynb` studies four equal-radius atomic balls, edge 5.3 Å,
radius 1.7 Å, no jitter and no periodic boundary. Versioned `input.json` uses
PyUnitWizard QuantityRecord for dimensional values; `input.pdb` is the original
provider submission. The observation report links both by SHA-256.

Independent circumradius formulas establish residence and face clearances; the
finite tetrahedron formula establishes hull volume. Tolerances are fixed before
execution: clearance absolute tolerance 1e-6 Å with zero relative tolerance,
hull-volume relative tolerance 1e-12. These checks do not certify a solvent
volume estimator's precision. The notebook explicitly retains the minimal
component with `min_size=0`.

Probe anchors 1.2, 1.4 and 1.7 Å distinguish a resident percolating cell, a
resident sealed void and no resident wet component. Four permeable exterior
faces form one exterior-link cluster at the first anchor. An 81-point probe
sweep, input geometry figure, independent tests and quantity-aware report make
the observations reviewable. A rigid-motion test additionally protects the
clearance reference.

Original fpocket is invoked through TopoMT's CLI provider route, with default
settings and the exact downloadable PDB. Its outcome remains separate from
native acceptance. The observed fpocket 4.0 run exits with code 1 because its
reader reports no atoms in this dummy HETATM/DUM structure. It is recorded as
`execution_failed`, with no pocket count, rather than interpreted as zero
pockets. This establishes an input-domain limitation for this comparison; it
does not establish native superiority or a provider defect.

The PDB rounds coordinates to 0.001 Å and cannot preserve explicit atom radii.
The notebook measures that discrepancy and reports DFND primitives on the
rounded input with the original explicit radii. The reference remains the
full-precision quantity-aware input; provider radius semantics remain its own.

Local execution used pinned DepDigest 0.12.0 from canonical tag commit
`0da46d9ff31fbe2f92e4e667a32868aebe840b39` in an isolated `/tmp` target. The
active editable sibling is older than TopoMT's declared minimum. No sibling
checkout or Conda environment was changed. Reports record imported versions
and the executable checksum without personal filesystem paths.

## Rules for adding a case

1. Freeze coordinates, radii, query/probe, units, tolerances and reference
   assumptions independently of observed engine output. Give the case a version.
2. Explain which ideal-shape expectations actually follow from the discrete
   union-of-balls model. A sampled shell is not a continuum shell. Generated
   catalog labels and a green implementation test are not independent oracles.
3. Inspect the input and raw results visually. Separate resident regions,
   transit, external links, geometric estimates and public reporting filters.
4. Vary one model/query parameter at a time. Distinguish physical topology
   changes, numerical errors, algorithm errors and unresolved references.
   Use case variants that address the physical question. Routine rigid-motion
   invariance checks belong in the DFND regression suite.
5. Run original providers when their input domains permit it. Preserve exact
   submitted inputs, settings and original outputs when execution completes;
   preserve an explicit unavailable/failed state otherwise. Never silently
   substitute a TopoMT reproduction or require peer agreement.
6. Execute from a fresh kernel. Retain reviewed outputs and a versioned report;
   reruns must not overwrite the frozen input/report. Add meaningful independent
   regression guards for the adopted claims. Verify the public rendered page.
7. Only then change the engine for a reproduced, understood defect. Record what
   the case supports and what remains unresolved, rather than turning plausible
   construction labels into assertions.

## Third adopted unit: exact shell opening — 2026-11-08

Issue #145 adds `shell_with_opening` as an exact subset of the adopted closed
wall. A strict 35-degree cap around +Y removes parent atom IDs 0–5, retaining
the remaining 66 coordinates/radii exactly. PDB rows retain serial/residue IDs
7–72. The public advanced constructor receives parent IDs through `atom_indices`;
raw local array offsets and mapped IDs are checked separately. Carrier-cell IDs
cannot be equated between the two retriangulated inputs.

The input/protocol commit `b6fe6e2` and independent system/reference commit
`2ca133d` precede first child native execution. Five independent-system code
cells establish an all-atom +Y ray clearance 1.819726044 Å, with conservative
cap bound 1.665782356 Å: both exceed the selected 1.4 Å probe. The same-probe
parent remains independently enclosed. The child's maximum hull-triangle
circumcover radius is 3.710130644 Å; 3 Å expanded balls cover that wall while
the origin remains free (clearance 4.168062464 Å). At 5 Å, the enclosing-ball
bound covers every finite-hull point. Bounds remain sufficient, with explicit
unresolved intervals rather than exact physical transition claims.

The separate native notebook has five code cells. At 1.4 Å the parent is a
central `void` with 33 resident cells and zero exterior links; the child is a
`pocket` with 35 resident cells and one exterior-link cluster. That cluster
uses new child hull face [6, 7, 8] in parent IDs, with native gate 2.010130644 Å
and geometric triangle area 16.148007904 Å². Unchanged parent hull triangles
remain covered by retained vertex balls at this probe, providing an independent
contact-location constraint. This is not a free aperture-area measurement or
an independently established physical mouth count.

At 3 Å the central child `void` has nine resident cells and no exterior link;
at 5 Å no resident wet component remains. The original 49-point probe sweep
retains nested resident availability and checks independently certified ranges,
leaving the remaining intervals unresolved. `min_size=36`, selected from total
central `n_nodes+1`, hides the child pocket while retaining its raw component,
support, parent mapping and physical result key. No native contradiction or
scientific-kernel fix was needed.

The short case index, quantity-aware records, four reviewed standalone figures
and execution receipt are versioned. Both notebooks run in fresh kernels
without original-provider execution, server requests or artifact writes. All
parent scientific artifacts/notebook bytes retain their protocol hashes.
Ordinary guards include independent geometry, rigid motion, explicit units
under nm/ps and pm/fs, live matched controls, mapped faces and reviewed records.
This is characterized source-workspace evidence, not a held-out blind panel,
volume qualification, general graph-path proof or installed/matrix qualification.

The next geometric question is a tube with independently justified passage and
bottleneck controls. Original comparisons for the opening can follow separately,
with their own atomic-model audit. #75/#76, the remaining synthetic inventory
and later molecular studies retain their gates.

## Second adopted reference and multi-provider comparisons

### Current independent system/native study — 2026-11-08

Issue #144 delivers a short closed-shell `index.md`, independent `system.ipynb`
and `dfnd.ipynb`, and the unchanged original `historical.ipynb`. All nine old
input/provider/report files and original notebook bytes retain their protocol
hashes. No original provider or CASTp job is executed or polled by these stages.

The protocol was frozen at `3a784df`, before the new staged native controls.
An existing 1.4 Å receiving regression and historical outcomes were already
known; this is characterization, not a blind evaluation panel. The independent
reference and its initial system notebook were committed at `3172ac9` before
fresh native observation. It provides three separately justified controls:

- 0.05 Å: a fixed straight ray has minimum all-atom clearance 0.095285334 Å,
  certifying access from the free origin to the exterior on the same atomic wall.
- 1.4 Å: the original covered-hull-triangle/free-origin certificate proves at
  least one enclosed probe-center component containing the origin.
- 5 Å: an enclosing-ball/convex-combination bound proves every finite-hull point
  covered by probe-expanded atomic balls, excluding finite resident support.

The older 0.2 Å anchor remains in the sweep with an explicitly inconclusive
reference disposition. A negative sufficient coverage margin does not prove a
leak, and unsuccessful fixed-candidate ray search does not prove closure. The
new small probe is a declared additional query, not a regenerated input or
tolerance fitted to native output. Certificate bounds are not exact topology
transition radii.

Fresh native observation agrees with the three justified claims: the 0.05 Å
central component has 128 resident cells and ten exterior-link clusters (current
family `channel`); the 1.4 Å central `void` has 33 resident cells and no exterior
link; the 5 Å query has no resident wet component. Ten contact clusters do not
establish ten independently certified mouths. The 49-point original sweep
exposes current states and nested resident-cell availability without asserting
monotone component counts. A `min_size=34` control hides the reported void while
retaining its raw support and physical result key.

`artifacts/native_study_v1/` retains the protocol, independent reference,
quantity-aware native observations, four reviewed standalone figures and an
execution receipt. Both notebooks run in separate fresh kernels, read shared
frozen inputs/reference files, and leave artifacts untouched on ordinary reruns.
Complete reports are folded for reading; a final fresh replay verifies identical
numerical records and all four figure bytes. No native scientific code changes
were needed for these controls.

This bounded notebook/reference extension does not complete #75/#76, the full
synthetic inventory, protein characterization or installed/matrix gates. The
0.2 Å enclosure remains unresolved at the stated reference scope. The next
geometric variant should derive an opening from this exact wall, preserve atom
correspondence and establish an independent access witness at the selected probe
before observing DFND.

### Historical combined study

`closed_shell.ipynb` freezes 72 atomic balls near a 6 Å sphere, atom radius
1.7 Å, spacing 2.5 Å, jitter 0.06 and seed 20261001. Its independent certificate
covers every triangle of the convex-hull boundary with the probe-expanded
atomic balls at 1.4 Å; the origin is free and inside the hull. This proves at
least one bounded probe-center region containing the origin, not the exact
global cavity count. The face covering radius is 2.029530723 Å and the margin
is 1.070469277 Å. Native barycentric containment identifies the central finite
cell and its sealed resident component: 33 nodes, no exterior links.

The 49-point sweep and three figures expose raw states and peer representations.
Bare-free-volume bounds concern total free space restricted to the finite hull;
they do not certify closure of the unexpanded balls or the numerical accuracy
of the native estimate (501.680510065 Å³).

Both notebooks invoke original fpocket 4.0, Pocketeer 0.4.0, AlphaSpace2 0.1.2
and pyCASTA 1.0.8 on a disclosed ATOM/DUM compatibility export. Pocketeer
completes with zero pockets for the tetrahedron and one for the shell;
AlphaSpace2 completes with one shell pocket. Original bundles are retained.
fpocket and pyCASTA fail on both inputs; AlphaSpace2 fails on the tetrahedron.
Failed runs retain causes and no pocket counts. pyCASTA reaches an upstream
tuple/dictionary mismatch after its tetrahedron filter eliminates all cells.
fpocket's shell malloc message is not diagnosed as physical memory exhaustion.
The shell's Pocketeer voxel volume (931.75 Å³) and AlphaSpace2 alpha-space
volume (91.023872376 Å³) have different definitions from DFND's estimate.

The [server-input audit](../castp/server_input_contract_2026_10_01.md) records
the existing CASTp clients and current web requirements. CASTp 3.0 rejects both
uploads before returning a job ID. CASTpFold accepts an atom-name-aligned HETATM
export for both cases; its jobs remain `submitted_pending` at the last recorded
poll. This is not a completed CASTp comparison. Cached evidence retains exact
submitted files, dates, settings and identifiers; notebook reruns do not upload.

## Previous pause and remaining gates

The user had paused after these two examples and their original-provider
comparisons. That scheduling boundary was superseded by the explicit
2026-11-07 resumption above. Obtaining and interpreting the two existing
CASTpFold jobs remains unresolved, independently of native development. Resume
those job IDs before any new submission and preserve input/radius-model limits.

Issue #76 remains open: these are two independent controls, not the full panel.
Issue #75 remains open: volume precision and uncertainty require their own
validation. Issue #60's remaining public support/provenance work is pending and
does not block this scientific study sequence. Continuous probe navigability,
biological generalization and publication-scale benchmarking are not delivered.

Guards: `tests/test_dfnd_regular_tetrahedron_reference.py`,
`tests/test_dfnd_closed_shell_reference.py` and
`tests/test_dfnd_benchmark_provider_evidence.py`. The executed notebook
is a separately run integration/documentation check; ordinary pytest does not
invoke an optional executable or rerun the entire notebook.

Local verification: 84 reference, evidence, primitive, query, synthetic and
reporting tests pass with Pytest Receptor, including under the exact controlled
PyUnitWizard feature source `23554a7aca31cba144ef248b9771d4668815dd1c` installed
in an isolated target. That pin corrects the first notebook's matrix collection
failure: the older controlled source lacked QuantityRecord. Its codec remains
provisional; public notebook instructions identify this development requirement.
The documentation build succeeds with eight existing warnings. Full matrix
evidence remains under #16 and must be assessed at the published revision.
