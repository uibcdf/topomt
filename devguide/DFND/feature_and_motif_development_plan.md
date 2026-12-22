# Development plan for topographic features and motifs from the DFN

**Status, 2026-12-22.** All six stages have passed on their declared
static controls. The [side-root study](inferred_side_roots.md)
qualifies the blind and returning branches on a straight corridor.
The [current stage 5 checkpoint](notebook_laboratory_checkpoint.md#stage-5-evidence-and-remaining-decisions)
records the verified scopes and their open transfer questions.
The [stage 6 closeout](stage_6_closeout.md) records the public
interpretation and the qualified relation for separately registered features.

The first internal query answers a question on
`shell_with_opening`. At the origin, can the probe fit, and if so, which
opening can it reach? The two strict backends reproduce the shell references
and the split-gate control. The sampled probe-radius tree now tracks how
chambers join and gain exits as the probe shrinks. Volume measurements now
locate the gains from each entrance on fixed spatial sections. Local-exit
measurements distinguish the central tube wall from the open roof of the
groove. The depth tree follows how deep regions join at a fixed probe radius. The two trees
give different meanings to a core or saddle. Both must locate their evidence
in three dimensions before a reader can interpret it in `Topography`.
The [method guide](component_motifs.md) explains the concepts.
The [laboratory checkpoint](notebook_laboratory_checkpoint.md#implementation-progress-for-the-two-plans)
tracks progress by accepted delivery. The [agreed hierarchy](taxonomy_architecture_decision.md#passage-and-confinement)
separates passage between boundary sets from confinement on a route.
The [probe thermodynamics and kinetics study](probe_thermodynamics_and_kinetics.md)
uses these supports to compare equilibrium weights, escape and transit. Its
surface application starts with [one exposed funnel](#surface-approach-to-a-funnel-inside-the-hull).
The study of [shared edges between components](#shared-delaunay-edges-of-distinct-wet-components)
records a second kind of spatial relationship inside the same convex hull.

| Stage and deliverable | Builds on | Owning Forgejo study |
| --- | --- | --- |
| 1. Locate anchors, regions and openings at one probe radius | Existing strict DFN and checked case fixtures | [#178](https://git.uibcdf.org/MolI/topomt/issues/178), reused by #179 and #180 |
| 2. Bracket access and build the [probe-radius merge tree](#probe-radius-merge-tree) | 1 | [#178](https://git.uibcdf.org/MolI/topomt/issues/178) |
| 3. Map newly reachable chamber volume and measure the volume on each tree branch | 1 and 2 | [#178](https://git.uibcdf.org/MolI/topomt/issues/178) |
| 4. Measure local exits and lateral enclosure | 1 for exits, 2 for trapping over a radius interval | [#180](https://git.uibcdf.org/MolI/topomt/issues/180) and [#178](https://git.uibcdf.org/MolI/topomt/issues/178) |
| 5. Build the [depth merge tree](#depth-merge-tree-at-a-fixed-radius), locate junctions and test their arms and alternative routes | 1 for the graph, 4 for surface saddles, 2 and 3 for route and volume comparisons | [#179](https://git.uibcdf.org/MolI/topomt/issues/179), with #180 for wall support |
| 6. Review each descriptor, motif and feature, including [cores and saddles](#read-cores-and-saddles-on-the-parent-feature), for delivery in BenchLab and Topography | Accepted evidence for the particular decision | The corresponding study above |

## Implementation handoff

**Stages 5 and 6.** Start with the [public baseline](wet_feature_delivery.md#1-establish-the-public-baseline)
for each family from strict DFND to the registry. Record the independent
reference, public observation and native evidence separately. Preserve
the atom roles, coast measurements and original graph predictions.

Keep the [island and two box seams](shape_measurements.md#check-the-union-before-judging-the-centroid)
as fixed-support regressions. The island centroid is blocked at both
probes. The box-union test resolved all four outstanding enclosures.
Automatic chamber boundaries and junction localization remain open.
The [common-plane Y control](notebook_laboratory_checkpoint.md#common-planes-on-the-y)
settled the spacing comparison for that geometry under [Forgejo #179](https://git.uibcdf.org/MolI/topomt/issues/179).

**Evidence leading to this experiment.** The sequence below records
the questions as they arose and the controls that followed.
The [four-window lineage study](../../docs/content/benchlab/synthetic/chamber_with_four_windows/lineage.md)
now identifies the central remnant without using its location, including in
an asymmetric one-cap transfer. In the [paired neck and mouth controls](../../docs/content/benchlab/synthetic/chamber_with_four_windows/neck_controls.md)
the strict-hop selection changes on the old hull when only the mouth
moves. Relative distances to all four mouths, including tied votes,
recover the registered chamber in both held-out structures. The two
unresolved votes in that pair occur in a single arm and both are physically
central. The [bent-arm controls](../../docs/content/benchlab/synthetic/chamber_with_four_windows/elbow_controls.md)
repeat the same undecided profile at two other windows and correctly
exclude two exterior hop ties. The [window expansion controls](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_expansion.md)
add accessible volume just past the east window while preserving the
unweighted graph and the central boundary. The [blind branch control](../../docs/content/benchlab/synthetic/chamber_with_four_windows/blind_flank.md)
changes exterior connectivity beside the window and repeats the original
equal profile and central inclusion result. The [offset aperture](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window.md)
retains the four-mouth component and adds two enclosed exterior cavities at
the open cut. Component-scoped lineage recovers both closed central voids
and the five earlier predictions. The relative profiles assign one
entirely interior region to the arm at the open cut. The
[whole-region limit](../../docs/content/benchlab/synthetic/chamber_with_four_windows/whole_region_limit.md)
measures that avoidable error separately from the error forced by
regions crossing the box. Use those two targets when reviewing the
next open-boundary criterion or a public chamber rule. The
[geometric vote transfer](../../docs/content/benchlab/synthetic/chamber_with_four_windows/geometric_votes.md)
tests two distances between free witnesses on seven matched models.
The shared closed lineage agrees at all fourteen larger cuts.
At the open cut both rules miss the north offset's misassigned
region, include a wholly exterior region on the south offset and
regress on all five old controls. The south offset misses central
volume before any hop tie is resolved. Stage 5 needs a criterion
that can examine the strict-hop assignment as well as the ties.
The [south-offset minimum](../../docs/content/benchlab/synthetic/chamber_with_four_windows/geometric_votes.md#what-can-whole-regions-recover-at-the-south-offset)
is attained by a connected union that restores the wholly interior
region 8 and removes 84% of the baseline error. The same diagnostic
on the north offset restores a single wholly interior region and
removes 82%. Compare an estimator based on closing transitions
against both measured optima and the five straight and bent controls
before considering finer boundary support. The
[connection-closure sweep](../../docs/content/benchlab/synthetic/chamber_with_four_windows/closing_connections.md)
and one registered midpoint refinement recover both whole-region
optima on the archived geometries and preserve all five controls.
The independently checked hull memberships confirm the separation
at the shared sampled radius. Qualify the adaptive procedure on
a newly registered window geometry before deciding the public rule.
The [two-offset chamber](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/index.md)
passes the physical geometry and closed-lineage checks and fails the
open-boundary transfer. Its three main omissions lose both connections
in the same sampled interval in which the local regions disappear.
Keep this as a new control when evaluating any alternative.
The [targeted event refinement](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/event_resolution.md)
confirms local extinction in narrow brackets. Distinguish direct
paths from paths that cross the opposite seeds when reporting
connection limits. This distinction explains region 18 and does
not solve the direct two-sided support of regions 43 and 45.

The [serial-neck experiment](../../docs/content/benchlab/synthetic/chamber_with_serial_necks/index.md)
tests two questions at the reference boundary. A proximal window can
delimit the chamber while a narrower distal neck limits through-access.
A connected set of whole regions can represent this chamber exactly,
while the two-offset control can require a cut inside a local region.
Compare the radius-and-area profiles of an enlarged central space and
its adjoining arms. Require a candidate to recover the moved neck as
well as the proximal serial neck, maintain the two offset apertures,
and transfer to an unseen chamber with a nonaxial or asymmetric local
constriction before promoting a general rule.

The [area transfer](../../docs/content/benchlab/synthetic/chamber_with_asymmetric_necks/index.md)
recovers both shifted boundaries in five systems. The area is bounded
at 0.9375 Å and conditions the selection among radius minima in known
arm directions. Preserve the two changed decisions and the arms with
one candidate as separate checks. The next counterexample places a
tighter distal neck immediately after the proximal window, with no
regular shaft between them. Test the effect of sampling positions and
area comparison on that case. Compare conservative geometric support
with a cut through a split region before public promotion under #179.

The [adjacent-neck challenge](../../docs/content/benchlab/synthetic/chamber_with_adjacent_necks/index.md)
identifies a window-selection failure even on the aligned grid. The
moved-neck control needs a smaller area ratio to trigger skipping than
the new case needs to retain its valid proximal window. Changing that
factor alone cannot resolve both. A separate half-step grid shift also
causes tied pairs at genuine minima. Localize those minima with spatial
brackets first, then distinguish sustained narrowing of the arm from a
short distal restriction that leaves the standard arm width on either
side. Assess that distinction before asking for public chamber support.

The [minimum refinement](../../docs/content/benchlab/synthetic/chamber_with_shifted_neck_plane/index.md)
excludes entire axial intervals with a common free point. It recovers
all registered minima across the three station phases, including a
window moved between the original samples. The [terminal sleeve pilot](../../docs/content/benchlab/synthetic/chamber_with_adjacent_necks/sustained_width.md)
uses a mean from a verified longitudinal volume. It separates the
enlarged section of the moved-neck control from the proximal window
with a narrower downstream constriction. Follow with interval-based
section areas and a rule for choosing a representative part of the arm.

The [interval-area study](../../docs/content/benchlab/synthetic/chamber_with_short_arm/comparison.md)
uses distance extremes to enclose area across each position interval.
It finds a stable clipped terminal segment in the short arm. A scalar
area reference fails in the tapered arm, while a stability gate
withholds both that result and the valid separated-neck result. Study a
longitudinal width profile to distinguish the recovery of ordinary arm
width after a neck from a sustained change toward the mouth.

The [longitudinal comparison](../../docs/content/benchlab/synthetic/chamber_with_taper_and_local_neck/index.md)
combines constriction and outlet areas with volume means of successive
spans. It recovers the tapered and separated-neck boundaries on all
three grids and preserves the remaining controls. In the mixed arm,
the measured constrictions exhibit both recovery and tapering while
the span means decrease. Keep this case unresolved for the current
rule. Test whether chamber-local support provides a stable window
decision when farther restrictions produce opposite changes in width.
An immediate-span comparison alone would also accept the first
section of the moved-neck control, which remains inside the chamber.

The [local chamber support study](../../docs/content/benchlab/synthetic/chamber_with_nearby_tight_neck/index.md)
compares a candidate to the preceding free-area mean and to the
smaller adjoining mean. Both resolve the earlier mixed profile.
In the new close-neck transfer, the following span is narrower
on average than the true window. The two-sided rule selects the
distal neck. The preceding-span rule recovers all 24 window checks
with its control-calibrated half-mean criterion. Vary the inner span
anchor and test a geometry with multiple internal constrictions
before generalizing chamber selection.

The [inner-anchor sweep](../../docs/content/benchlab/synthetic/chamber_with_two_internal_necks/index.md)
replays the half-mean rule at four starts with the same refined
constrictions. Moving the start towards the center admits internal
constrictions. Moving it towards the first constriction can skip
valid chamber windows. The new chamber retains a continuous path
past both internal constrictions at a radius where the true window
is covered. Test which radius-dependent changes provide independent
evidence about a candidate window and where that evidence can
qualify a selection from the area profile.

The [radius-cut comparison](../../docs/content/benchlab/synthetic/chamber_with_wide_window_and_distal_neck/index.md)
separates first loss of the east mouth anchor from later changes in
the center-facing blocking plane. A probe scale tied to the west
window improves the result on similar arms. A wider east window
remains open at that scale, and a later cut can move past a valid
boundary into the chamber. Retain the difference between a split
of occupied space and disappearance of a witness. Study the sequence
of those events alongside bounded area and volume before treating a
radius-dependent cut as a chamber boundary.

The [closure-order study](../../docs/content/benchlab/synthetic/chamber_with_laterally_offset_window/index.md)
finds that earliest closure and smallest open area select the same
station in six arms, and recover two known windows. A displaced
passage remains open beyond axial contact. A separate check shows
that a span can retain positive free volume after its fixed witness
is excluded. Carry the actual component attachments and clipped
volumes into the next multi-arm comparison. Require consistent
support for a common chamber across the arms before publishing
individual window assignments.

The [staggered-arm comparison](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/index.md)
recovers all four windows at one sampled radius in the wider
variant. In the tighter north variant, exact monotone predicates
rule out a common radius for retaining the interior north span
and separating the exterior east span. Both spans retain free
volume at their respective cuts. Test local boundary assignments
at their own scales, map each retained side back to the common
open-probe component, and require compatible attachments before
assembling a chamber.

The [local-window experiment](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/local_windows.md)
does that assembly with exact face attachments on a spatial
refinement of the open support. Geometry retains every tested
combination. A relative drop in the neighboring mean areas
recovers the wider chamber and prefers an internal north
constriction in the tighter variant. Both placements in the
tighter north arm have positive volumes on either side and
preserve the same hull-mouth incidence. Use chamber-side
lineage across radii to test whether those alternatives can
be distinguished. The two-chamber tube qualifies the geometric
partition on a second shape.

The [span history](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/span_history.md)
follows each surviving volume to its preceding parent on a fixed
support. The sequence from both targets to center only and then
to neither occurs once inside the chamber and twice outside.
At the first east disconnection its terminal opening survives.
At the first north loss the entire terminal face is covered.
The [matched terminal edit](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/terminal_control.md)
keeps the north opening available after the chamber window closes.
It reproduces the distal east signal at a true window. In both
sampled trees the first east span joins the center before the
first north span. Retaining the north span by choosing one
ancestor necessarily keeps the exterior east span.

The [branch walks](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_attachment.md)
use that tree to choose a source and two targets on the open DFN.
N1 favors the center with both equal node starts and uniform starts
in the surviving volume. E1 ties with equal node starts and favors
the center by volume. The registered joint rule leaves E1 unresolved.
All three geometries preserve the open crossings and footprints.

The [graph comparison](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/graph_boundaries.md)
shows why the initial distribution matters. Distances, extreme cuts
and voltages split both surviving first spans. Requiring a whole
span on either side recovers N1 and leaves E1 tied. The
[moving throat](../../docs/content/benchlab/synthetic/two_chamber_tube/moving_throat.md)
provides a stronger control on what a single graph can reveal. Follow
the [graph study sequence](#boundaries-from-crossing-graphs) below.

For the staggered chamber, test the same rule on a different local network. Register a
geometry with independently known windows and three separate components
along each tested arm (center, first span and next span). A lateral
offset near the east restriction could break its crossing symmetry.
Check the changed graph, anchor ownership and clipped volumes before
scoring. Keep the two starting laws and unresolved outcomes, including
overlaps. Report an incorrect assignment separately from an abstention.
Do not fit a threshold to the observed east and north probabilities.
Keep public promotion unchanged pending transfer and review.

On the three-arm Y, the first hop estimator misses its spatial tolerance. The opening fronts
separate the correct arms but form five pieces. The worst pairwise detour
now yields a connected, 31-region separator containing the construction
origin. The three entry-specific walks independently place an immediate
choice of arms at region 55. Removing it leaves three arms when restricted
to the 48 regions that survive every entry, and leaves the three mouths
connected on the 85-region DFN. Removing 55 adds two hops to the shortest
east–north route and four to west–north. East–west keeps its 30-hop route.
The union of shortest bypasses for each pair now has saved region IDs.
[Three-entry measurements](../pending_proposals/dfnd_channel_junctions.md#the-choice-of-arm-from-each-entrance)

The [channel strategy](#from-mouth-fields-to-local-junctions) specifies how to
combine the four measurements. The graph-only prototype distinguishes a
four-way crossing from two successive junctions with the same four mouths
on ideal trees and on two independently checked 94-atom controls. Two
nearby atomic forks are resolved at +2 and +3 extra detour hops and merge
at +4. On the Y, returning regions to the arms in two orders leaves 7 and
8 regions. Both cuts preserve all three independently identified arms and
both omit the region containing the reference origin. Review the spatial
meaning of a junction with the maintainer before changing the estimator
or adding a public motif. [Full width scan and independent spatial checks](../pending_proposals/dfnd_channel_junctions.md#four-mouth-atomic-controls-and-the-spatial-extent-of-the-y)

The directed walks also measure the cost of a detour. Fourteen Y regions
are absent from successful uphill routes in all three orientations.
Witness paths show how a probe can still leave them by taking steps back
toward the entry. Each of these 14 lies on a simple east–west route
on the undirected Y. Compare a physically capped side arm with a
matched arm that reconnects to the main passage, retaining two exterior
mouths in both. [Undirected routes and proposed control](../pending_proposals/dfnd_channel_junctions.md#can-a-trapped-region-still-carry-traffic-between-mouths)
· [Original and target-directed walks](../archive/dfnd_patch_first_passage.md#fugitive-walks-and-the-cost-of-escaping-a-trap)

The [point-query tests](../../tests/test_dfnd_anchor.py)
recover the shell's three outcomes, both endpoints of its independent escape
bracket, and the two gates in one tetrahedron. All four initial sweep
controls now pass, including the thin-tube midpoint through fragmentation.
The separate atomic-radius experiment reproduces the independently checked
centroid outcomes at five probes. The sampled tree follows every finite region
and boundary opening at the tested radii. The two-chamber tube separates
the mouth and interior events. Branch volumes and the shell's whole-hull
and section gains have numerical bounds. The [unequal-neck chamber](../../docs/content/benchlab/synthetic/chamber_with_unequal_necks/index.md)
resolves the entrance order and the tie between the chamber halves. The
[wall and local-exit survey](../../docs/content/benchlab/synthetic/local_exits_and_walls.md)
now locates exits on all four stage 4 controls. The two lattice labels
remain compatible with the separate passage and confinement evaluations.
[Anchored escape study](../pending_proposals/dfnd_anchored_escape.md)

| Work to pick up | Evidence available now | Evidence the next delivery must add |
| --- | --- | --- |
| Stages 1–3, fit, escape and chamber growth (#178) | Four initial sweeps, [bounded atomic radii](#access-under-bounded-atomic-radii), sampled tree, [shell volume overlay](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb) and [entrance-specific volume regressions](../../tests/test_unequal_necks.py) | Accepted on the declared static controls. |
| Stage 4, local exits and walls (#180) | Tube wall cover, continuous groove prism, seven stations on both cube transects and all 49 physical openings in each lattice. [Evidence and controls](../../tests/test_local_exit_study.py) | Measurements accepted on their stated supports. Stage 6 keeps the current families and tests [localized route evaluations](taxonomy_architecture_decision.md#passage-and-confinement) before new promotions. |
| Stage 5, branches, cycles and surface passes (#179) | [Accepted on the declared controls](notebook_laboratory_checkpoint.md#stage-5-evidence-and-remaining-decisions). | Recover the qualified spatial result from the parent in stage 6. Keep the [wide blind arm](../pending_proposals/dfnd_channel_junctions.md#one-broad-window-can-carry-two-disjoint-routes), the two offsets and the two-depression saddle as distinct scope checks. |
| Adjacency between distinct wet components ([#181](https://git.uibcdf.org/MolI/topomt/issues/181)) | Covered atom-pair edge and independently verified detour in the six-atom case | Qualify the component-to-edge incidence, including the shared-vertex negative control, separately from the traversal graph. [Study record](../pending_proposals/dfnd_shared_component_edges.md) |
| Probe experiments and the in-hull funnel | Independent shell bounds, frozen two-mouth walk, analytic strip and waiting/flight controls | With disjoint volume measurements, qualify [wall area by source atom](probe_thermodynamics_and_kinetics.md#wall-area-from-the-change-in-habitable-volume) (#182, chemistry under #151). The [probe study deliveries](probe_thermodynamics_and_kinetics.md#how-to-carry-the-study-into-benchlab) cover the walks and the funnel. |
| First synthetic trajectory for probe passage ([#187](https://git.uibcdf.org/MolI/topomt/issues/187)), after the static controls | The matched-frame work supplies atomic identities. The two continuous gate schedules still need to be frozen. | Demonstrate [passage through sequential gates](dynamic_topology.md#passage-through-two-gates-in-time-order) in opening order and certify its failure in reverse within the same time window. |
| Temporal association between distant gates (#154, #192) | The [analytic conformational MSM controls](../pending_proposals/dfnd_conformational_msm.md#executed-analytic-controls-2026-12-07) recover the state-mean and within-state contributions. | At a fixed probe radius, measure two independently controlled gates on matched frames. Compare the projected covariance with direct pairs from held-out trajectories before using a signal for adaptive sampling (#193). |

For a new fixture, commit the input, its units, the reference construction
and the expected interval or spatial support before inspecting the proposed
detector. Compare regions by source atoms, physical witnesses and opening
incidence. Local integer IDs can change between representations. If the
independent check and DFND disagree, save both results and the smallest
reproducer in the owning study and pause for maintainer review. An inconclusive
bound stays open with its uncertainty. The 33 geometries in the [common
replay](notebook_laboratory_checkpoint.md) supply regression controls as
needed. Frame-to-frame correspondence has its own [trajectory plan](dynamic_topology.md).

For comparisons with other methods, begin with the two gates whose passage can
be decided independently. The molecular follow-ups ask where the two lysozyme
mouths lead and whether access helps locate a fragment within a known pocket.
The [comparison studies](research_program.md#comparison-studies) give the
evidence needed for each question and link to its Forgejo issue.

### Decisions from the implementation review (2026-12-07)

- Report the probe's fit against *all* atoms even for a center outside the
  finite hull. Only a strictly free point with a known finite component can
  have a proved empty set of reachable openings. Missing evidence, contact
  and an exterior point must be distinguishable in a saved observation.
- Compare supports using source atom identities and the physical opening
  patches. A face or edge point can touch several closed carriers. Keep every
  valid incidence, including after reordering the carrier records. Apply
  exact predicates to the received coordinates and probe in nm. For a point
  defined to lie on an atomic edge, construct it from the received vertices.
  In the six-atom input an inward shift of one binary64 step in height removes
  both incident hull patches while preserving the finite component. The frozen
  shell and its molecular reader differ slightly in carbon radius. Reuse the
  [existing radius check](../../tests/test_benchlab_strict_concavities.py) and
  the independent anchor references at each reported probe.
- Existence of a route at one radius supplies a datum for a radius sweep.
  For a bracket, retain a lower path and evidence that rules out all routes
  at the upper endpoint while the anchor still fits.
  Capacity, depth and random-walk probabilities answer different questions.
- Reuse these point observations for [distant-feature association](dynamic_topology.md#association-between-distant-features).
  Preserve site identity and distinguish a physically inaccessible site from a
  missed observation. A radius sweep changes the probe on one structure.
  To measure evolution, hold the probe fixed and obtain time-ordered structures
  or a [conformational MSM with a declared lag](../pending_proposals/dfnd_conformational_msm.md).
  Validate that observation on saved trajectories before making an
  [adaptive sampling decision](../pending_proposals/dfnd_adaptive_sampling_feedback.md).

## 1. Locate anchors, regions and openings

The first regression uses the frozen `shell_with_opening` input and its
named origin. Enter through `get_topography` with `method='dfnd'` and
`connectivity_policy='shared_faces'`. Use `topography.dfnd.at_probe` for the
other radii, with explicit length units. The [internal query](../../topomt/dfnd/_anchor.py)
locates the anchor against all atomic balls, identifies its finite region when
free and returns its reachable hull openings with their supporting face patches.
Use the [region graph](../../topomt/dfnd/region_graph.py) and
[probe query](../../topomt/dfnd/data.py). Traverse inside the finite hull.
Crossing a common exterior node could falsely join two interior regions.

**Reproduce the input.** Use the 66 retained atoms of the
[frozen shell JSON](../../docs/content/benchlab/synthetic/shell_with_opening/artifacts/shell_with_opening_v1/input.json),
SHA-256 `3a62da60d3812707f254d7a393f61e9f2f241fa103a9a546afa2d12d1d2b4b77`.
Follow the [public study's preparation](../../docs/content/benchlab/synthetic/public_study.py).
The PDB supplies the parent topology. Restore the full-precision coordinates
from the JSON and compare the selected vdW radii with the recorded 1.70 Å
for every atom. Apply the strict query explicitly with `min_size=0`
and one worker. The reference uses local atom indices. Map them through
`derivation.parent_atom_indices` when comparing with the parent's public
selection. Check the source digest, units and atom mapping against the
[validator model](../evidence/reference_validator_edge_volume_v1/original_retry/shell_with_opening/profile_0/model.json).

**What the query must return.** Retain the anchor coordinates and units,
frame, probe, hull membership (interior, boundary or outside) and strict
fit. Distinguish an overlap, equality at contact, and an unresolved decision.
For a free point return its component, all incident local regions and face
patches containing that point, and the reachable physical openings. A point
inside a sealed region has a proved empty opening set. A point on a free
shared face or edge can belong to several closed tetrahedral supports in the
same component. Test that reversing the order of those supports gives the
same answer. The [local locator](../../topomt/dfnd/core/probe_regions.py)
assumes a contained, strictly free witness when it takes its single-region
shortcut. Check containment and all-atom clearance before calling it.

**First acceptance test.** At 3 Å the origin is free and enclosed. At 1.4 Å
it reaches one opening. At 5 Å it is excluded. Replay these decisions with
the same coordinates and center hull, the checked molecular radii and strict clearance $c>r$.
Check region membership and opening incidence against the independent reference.
Distinguish a proved negative from an unresolved query. Add the six-atom
regression in which two regions occupy tetrahedron B at 1.4 Å and join at
1.0 Å. The anchor query must preserve that distinction even if both records
have the same four source atoms. [Shell with opening](../../docs/content/benchlab/synthetic/shell_with_opening/index.md) · [Separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md)

The existing [shell reference test](../../tests/test_shell_opening_study.py)
checks the three physical outcomes. The [public split-gate test](../../tests/test_dfnd_shared_faces.py)
checks the component and opening owners. The [anchor regression](../../tests/test_dfnd_anchor.py)
supplies physical points and checks the returned supports on each available
strict backend. The [study record](../pending_proposals/dfnd_anchored_escape.md)
gives the input identity, probe radii and observed supports.

## 2. Follow access across probe radii

For each fixed position, record three limiting probe radii. Compute local fit
from all-atom clearance. For communication with an interior anchor and escape
to each boundary window, seek the widest complete route to the specified
target. With strict clearance these limits are suprema. Match windows by their
spatial support across radii and keep splits, mergers and ambiguous matches.
Bracket each transition using repeated fixed-mesh queries. A traversable path
supplies a lower bound. Separation from every route to the target at the larger
probe supplies an upper bound. For loss of escape, check that the anchor still
fits. Record contact convention, interval endpoints and supporting evidence.

**Acceptance tests.** Reproduce the shell origin's stored escape bracket with
its full-precision endpoints. In the sealed dumbbell the chamber anchors must
communicate at 1.4 Å and separate at 2.2 Å while neither reaches the exterior.
In the pinhole shell, lowering the probe from 1.4 to 1.0 Å must add a second
opening to the same interior. In the thin tube, follow the midpoint from a
two-mouth channel at 1.4 Å into one of four enclosed regions at 1.7 Å.
These controls exercise interior communication, per-mouth access and component
splitting independently. [Shell bracket](../../docs/content/benchlab/synthetic/origin_access_brackets.md) · [Dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) · [Pinhole shell](../../docs/content/benchlab/synthetic/two_openings_pinhole/index.md) · [Thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md)

### Access under bounded atomic radii

Keep atom centers, hull, anchor and target window fixed. Vary each atomic
radius within a declared interval. The largest admissible balls give the
smallest free set and the smallest balls give the largest free set. A path
in the former certifies access in every intermediate model. If even the
latter has no exit and the anchor still fits with the largest balls, it
is enclosed in every model. Exclusion even with the smallest balls proves
exclusion throughout. Two admissible realizations with different outcomes
prove model dependence. For correlated radius assignments, verify that both
witnesses obey the specified constraints. A bound alone may be inconclusive.
Apply the strict $c>r$ contact rule to every model. Report the atomic-radius
bounds separately from numerical tolerances. The centers stay fixed here.
[Numerical policy](numerical_policy.md) · [Independent validation study](https://git.uibcdf.org/MolI/topomt/issues/41)

**First control.** Use the ideal 5.3 Å regular tetrahedron and its centroid.
Allow each 1.70 Å atomic radius to vary independently by up to 0.02 Å.
For the two equal-radius extremes, face clearance is $5.3/\sqrt{3}-R$,
about 1.33996 and 1.37996 Å. The centroid fits even at 1.40 Å with
$R=1.72$ Å. Certify escape at 1.30 Å for every admissible model and
enclosure at 1.40 Å for every one. At 1.35 Å return the open $R=1.68$ Å
and enclosed $R=1.72$ Å models as witnesses. Preserve the affected atom
IDs, assumed bounds and which target each proof covers. The ±0.02 Å band
is a choice for this experiment. A molecular band needs its own justification.
[Ideal input and analytic thresholds](../../docs/content/dfnd/worked_tetrahedron.md)

**Measured on 2026-12-07.** The [BenchLab calculation](../../devtools/benchlab/radius_bounds.py)
accepts the two strict endpoint results at a fixed probe. It records the
radii by source atom, the anchor's classification and the patches reachable
on a specified planar hull facet or on the entire boundary. The [tests](../../tests/test_benchlab_radius_bounds.py)
reproduce the independent power-cell result on both backends at 1.30, 1.35,
1.40, 1.54 and 1.60 Å. At 1.54 Å, escape is impossible throughout the box
while residence changes with the atom radii. A heterogeneous-radius control
also keeps one facet covered while another permits escape. The first
implementation covers independent closed intervals; correlated assignments
would need evidence that each proposed witness is admissible.

### Probe-radius merge tree

Build a dendrogram of the connected parts of the finite free space as the probe
radius decreases. Fix the atomic centers $a_i$, radii $R_i$ and center hull
$H$. The all-atom clearance is $c(x)=\min_i(\lVert x-a_i\rVert-R_i)$. The free sets
$F_r=\{x\in H:c(x)>r\}$ grow by inclusion. A local clearance maximum, which
can occupy a connected plateau, gives rise to a branch. Two branches join at
the limiting radius of the widest complete interior path between their anchors,

$$
r_{AB}=\sup_{\gamma:A\leadsto B,\;\gamma\subseteq H}\;\min_{x\in\gamma}c(x).
$$

Match regions between successive `shared_faces` queries using spatial containment or
checked interior witnesses. A tetrahedron can contain two regions that later
join. Keep the supporting regions, face patches and radius bounds for each
event. Mark contact with each named mouth on its branch. Merge branches only
when they connect inside the hull. A wider alternative passage can determine
the first join. A later bypass adds a route within an existing component, so
retain the full graph for the stage 5 route tests. The current `local_capacity`
hierarchy ranks admitted gates in one query and supplies candidate chambers
and throats. At each tested radius, a cut through the new tree must recover
the independently checked partition on the declared support. Label a tree
verified at named anchors with those anchors. A claim for the entire free
space needs coverage of all its regions. Record unresolved intervals when
the sweep cannot distinguish events or exclude an intervening branch.
[Current hierarchy and its controls](component_motifs.md#2-canonical-and-experimental-parts)

**Dendrogram and graph test.** Use the five-node chain *left mouth, A, throat,
B, right mouth* with clearance limits $2,3,1,3,2$ Å. Each edge opens when
both endpoints admit the probe. The diagram marks thresholds crossed on
decreasing the radius. These numbers define an illustrative graph fixture.

```text
Probe radius (Å)           Interior connectivity
      1                          A joins B
                                /         \
      2                 left mouth       right mouth
                             |               |
      3                  chamber A       chamber B
```

At 2.5 Å both chambers are enclosed. At 1.5 Å each reaches its own mouth and
the chambers remain internally separate. At 0.8 Å the interior connects them.
At exactly 1 Å the strict contact rule still excludes the throat.
Draw a profile with the five positions along X and their limiting radii on Y,
beside the dendrogram of the same data. Plot the radius in Å with small probes
at the top. For a branched network, choose an order that groups siblings.
Swapping siblings must preserve every merger and its spatial support.
Horizontal spacing has no distance or reaction-coordinate interpretation.
If a view uses $1/r$ (Å⁻¹) or the dimensionless $-\log(r/r_0)$ for positive
radii, label the transformation and give $r_0$ for the logarithmic view.
Keep the physical bounds and prominence in Å.
This is a geometric accessibility landscape. A free-energy interpretation
would require an equilibrium probability and a temperature. Interpreting the
lobes as attraction basins would require a rule assigning positions to maxima.
[Becker and Karplus on disconnectivity graphs](https://doi.org/10.1063/1.473299)

**Physical acceptance.** Start with the two named anchors of the frozen
dumbbell. Their interior join lies between the 1.4 and 2.2 Å observations.
Both anchors are enclosed at those probes. Then freeze a two-chamber tube
with terminal mouths wider than its central throat. Independently bracket
the internal join and escape from each chamber through its own mouth. Accept
the predicted event order when the upper bound on the join lies below both
lower bounds on escape. Include a traversable interior path below the join
and independent separation above it. The six-atom control also tests two
separately open regions at 1.4 Å on a shared tetrahedral carrier. [Dumbbell evidence](../../docs/content/benchlab/synthetic/dumbbell/index.md) · [Separated gates](../../docs/content/benchlab/synthetic/separated_gates/index.md)

**Accepted on the static controls, 2026-12-07.** The [sampled tree](../../devtools/benchlab/probe_radius_tree.py)
matches a physical witness from every larger-probe component to its smaller-probe
owner. It repeats the operation on the boundary, preserving independent opening
identities and their incidence. Each link refers to its two cuts, and includes
the receiving local regions and face patches. Missing membership preserves
the cuts and withholds the affected event summary. A point query brackets
interior communication, any-mouth escape or access to a specified boundary
position. It retains one-sided bounds when the sweep misses a transition.
The signed local clearance has independently inspectable atom and distance
supports. The intervals between sampled cuts can contain further events.

The [twelve-ball control](../../docs/content/benchlab/synthetic/two_chamber_tube/index.md)
was frozen in `85bbc59` before the first native run. Its limiting radii are
2.17830 Å across the central throat and 2.80330 Å to each chamber's own end.
Python and Rust place the transitions in disjoint brackets, (2.15, 2.20]
and (2.78, 2.85] Å. The [tree tests](../../tests/test_probe_radius_tree.py)
also cover equality in the five-node graph, sibling order, openings that
merge in the six-atom gates and an accessible detour on the asymmetric
dumbbell. The [sealed dumbbell test](../../tests/test_dfnd_anchor.py)
checks the interior join of enclosed anchors. These results qualify stage 2
on its declared static supports. Branch volumes belong to stage 3.

## 3. Measure where and how a chamber becomes accessible

Fix a spatial support $S$, a boundary target and two radii $r_s<r_l$.
Write $F_r$ for free probe-center positions and $A_r$ for positions that
can reach the target inside the hull. Implement an overlay in common coordinates
for $D=S\cap(A_{r_s}\setminus A_{r_l})$. Return two disjoint supports with
bounded volumes in Å³. In $D\setminus F_{r_l}$ the smaller probe fits for the
first time. In $D\cap F_{r_l}$ the larger probe could already fit but lacked
a route. For any-mouth access, take the union at each radius before computing
the difference. Benchmark against independently checked spatial supports and
volume bounds. Changing node or tetrahedron counts cannot quantify this gain.

Use branch width in the radius dendrogram to show the bounded probe-center
volume of that branch at each measured radius, on a common scale in Å³.
Identify the support whenever the reader selects an interior anchor or a
particular mouth. An enclosed chamber has habitable volume even when its
volume reachable from any mouth is zero. Test both readings on the shell at
3 Å. Leave width unencoded when volume is unresolved.

**First volume test.** Use the whole hull and any-mouth escape on the shell,
from 3 to 1.4 Å. All the larger probe's free space was enclosed and all the
smaller probe's free space reaches the opening. The newly connected volume
must therefore equal $V(F_3)$, about 9.828 Å³. The newly habitable gain must
equal $V(F_{1.4})-V(F_3)$, about 110.106 Å³. Construct both expected intervals
from the stored outward bounds, subtracting opposite endpoints for the difference.
Each measured interval must overlap its reference and meet the original $k=24$
absolute and relative width targets for this shell. In the surface groove, from
2.2 to 1.4 Å, the single free region reaches the exterior at both endpoints.
Its previously habitable contribution to the any-mouth gain is exactly zero.
These whole-hull identities give independent tests for the overlay. [Certified volumes](../../docs/content/benchlab/synthetic/reference_validator_report.md) · [Full-precision reference data](../evidence/reference_validator_edge_volume_v1/README.md) · [Surface groove](../../docs/content/benchlab/synthetic/surface_groove/index.md)

**Spatial test.** Repeat the overlay with the chamber's interior anchor as
target. This tracks internal growth even while all entrances are closed. Map
each gain to spatial sections fixed in Å before the sweep. Order their gains
by radius and show the supporting positions, the first interval of access
from each entrance and ties at the available resolution. In the tapered tube
the smaller probe can fit beyond the accessible axial segment in a separate
void. That point must stay outside the entrance's growth map. For a chamber
with two necks, freeze a control with two independently located constrictions
and distinguishable opening radii before inferring which side becomes
accessible first. Loss of escape at a surviving anchor alone leaves the
number and location of necks undetermined. [Tapered tube](../../docs/content/benchlab/synthetic/conical_channel/index.md)

### Enclosed volume across probe radii

**17 December 2026.** The [live volume balance](center_volume_balance.md)
recovers the three full-hull curves of the opened shell and the four
closed-shell profiles. The spatial cuts and the interval proof remain
independent study checks. The reader addresses one radius at a time.
Correspondence to earlier openings still needs the radius tree.

For a fixed spatial support $S$ inside the center hull $H$, measure
$V_{\rm fit}(r)=|S\cap F_r|$. Let $A_r$ contain every free center that can
reach any physical hull opening along a path in $H$. A path may leave $S$.
Measure $V_{\rm ocean}(r)=|S\cap A_r|$ and
$V_{\rm enclosed}(r)=|S\cap(F_r\setminus A_r)|$ in Å³. Plot the three curves
on the same radius axis. Sum every open region once even if it reaches
several mouths. Check $V_{\rm fit}=V_{\rm ocean}+V_{\rm enclosed}$ against
independent, outward volume bounds. Both $F_r$ and $A_r$ shrink as $r$ grows.
The enclosed volume can grow when an exit closes and fall as the remaining
space fills. For $u\le r\le v$, the endpoint volumes bound the entire interval.

$$
\max(0,V_{\rm fit}(v)-V_{\rm ocean}(u))\le V_{\rm enclosed}(r)
\le V_{\rm fit}(u)-V_{\rm ocean}(v).
$$

Use opposite outward endpoints when subtracting volume bounds. Refine a
radius interval if the resulting bounds leave the question unresolved.

**Interval control on the shell.** Use $S=H$ and the full-precision model
identified in stage 1. The reference gives zero enclosed volume at 1.4 Å,
about 9.82843 Å³ at 3.0 Å, and zero habitable volume at 5.0 Å. It also gives
a stronger test over a continuum. At 2.02 Å, replay the 218 covering
subtriangles on the 128 facets of the validator hull. Their vertices lie
strictly inside their respective expanded balls. The balls are convex and
the partitions cover every face, so the hull stays sealed at every larger
radius. The independently verified lower volume at the recorded 3.0 Å
exceeds 9.82 Å³. Every one of those center positions still fits at every
smaller radius. Hence **more than 9.82 Å³ are habitable and enclosed for
every probe from 2.02 through 2.99 Å**. This is a reference prediction for
DFND. Replay the point controls, then require the interval claim to carry
its enclosure and volume evidence. A finite list of agreeing samples leaves
the intervening radii unverified. [Hull cover and subdivisions](../../docs/content/benchlab/synthetic/shell_with_opening/artifacts/access_bracket_v2/certificate.json) · [Validator model](../evidence/reference_validator_edge_volume_v1/original_retry/shell_with_opening/profile_1/model.json) · [Volume bounds](../evidence/reference_validator_edge_volume_v1/original_retry/shell_with_opening/profile_1/verification.json)

For each enclosed chamber, retain the smaller-radius openings it previously
reached, or mark it already enclosed at the start of the sweep. This preserves
the difference between a one-mouth recess and a chamber that lost both exits
of a channel. Use the groove as an open control at its verified probes. A
claim that an entire valley stays open needs coverage of its support and
radius interval under stage 4.

**Measured on 2026-12-07.** The [regional volume calculation](../../devtools/benchlab/probe_access_volumes.py)
clips each atomic power cell to the same center hull and optional fixed box.
The sum of the clipped cell volumes must equal the geometric support volume
exactly. Only the free part contributes to a branch. On a face with several
component labels, radial minima on the face and its edges separate the
contributions of the free corners. Strict DFND supplies the finite component
identities and openings. The integral uses the validator's outward analytic
edge primitive. A separate eight-octant control checks the sphere formula.
The [regressions](../../tests/test_probe_access_volumes.py) include unequal
radii, a section that reaches a target across the other half of the hull,
an empty section, two mouths reaching the same region, unresolved inclusion,
and the separate void at 14 Å in the tapered tube.

On the [shell](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb),
the 3 to 1.4 Å any-mouth gain comprises 110.1056 Å³ newly habitable and
9.8284 Å³ previously habitable. All clipped volumes and both gains meet
the stated width targets. The newly habitable contribution on the cap
side of the fixed equator is 58.5715 Å³ and on the opposite side it is
51.5341 Å³. The enclosed-volume proof checks 218 subtriangles on the
128 exact facets at 2.02 Å and binds the lower volume to the archived
3 Å receipt. The [capture](../../devtools/benchlab/shell_access_volumes.py)
retains the branch link and opening IDs. The open groove gives an empty
previously habitable contribution at its two tested radii.

**Stage 3 acceptance.** In the [chamber with unequal necks](../../docs/content/benchlab/synthetic/chamber_with_unequal_necks/index.md),
both mouths are open at all four probes. The axial geometry independently
locates the left and right constrictions. Decreasing the probe gives each of
the two chamber halves access to the left mouth between 2.36 and 2.32 Å
and to the right mouth between 1.88 and 1.84 Å. Both vestibules reach
their nearer mouth at the largest probe. The strict Python and Rust DFNs
agree with the full-hull reference on every entrance-to-section connection.
The positive section volumes and both kinds of gain agree with the independent
section bounds at the declared precision. Taking either end at 1.84 Å gives
the same 8.8357 Å³ of chamber. These controls close stage 3 on fixed models.

**Volume versus probe radius on a selected support.** Keep the user's atomic
model and center hull fixed throughout the sweep. Put the received probe
radius in Å on X and the selected probe-center volume in Å³ on Y. Default
to the union reachable from any mouth and display the habitable and enclosed
volumes for comparison. Allow counting in the whole system or a specified
spatial support while paths explore the whole model. A new atom selection
that changes the obstacle set requires its own model identity. Preserve gaps
or radius brackets around unresolved transitions. The
[seven-radius shell notebook](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb)
implements this view in BenchLab for the whole hull and two fixed half-hulls.
General molecular selection and a public plotting entry point belong to
stage 6 after synthetic qualification under [#178](https://git.uibcdf.org/MolI/topomt/issues/178).

## 4. Measure local exits and lateral enclosure

Partition a candidate corridor into stretches of stated physical length. In
each stretch, test for a path to the hull within a neighborhood of declared
width. Record the path or separation, its opening, the directions and distances
to lateral walls and the supporting atoms. Compare a tube with terminal exits
against an elongated depression with an upper exit. This measurement can
distinguish them even when every fitting probe in either one can escape.

**Acceptance tests.** Recover the groove's verified upward route from its
midpoint at 1.4 and 2.2 Å and the straight tube's through-route. Certify more
stretches before attributing a distributed upper exit to the whole groove.
To conclude that a depression never traps a fitting probe, specify the support
and radius interval, establish habitation and cover every habitable position
throughout that interval, including positions newly freed as the probe shrinks.
Return the sampled extent or unresolved extent where this coverage is missing.
Evaluate lateral enclosure at the same declared scale on the two cubes with
49 matched openings at 0.4 Å. Preserve each opening's owner and patches for
the separate passage and confinement evaluations. [Wall study and paired controls](../pending_proposals/dfnd_channel_wall_evidence.md) · [Straight tube](../../docs/content/benchlab/synthetic/straight_tube_narrow_dense/index.md)

**Review under #180, 16 December 2026.** The [confinement review](confinement_and_percolation_review.md)
separates the share of free volume offering straight exits, angular
exposure and lateral access along a route. Keep the [bounded slab
search](u_departure.md) for specific geometric questions. Compare fast
exit witnesses with these controls before considering a new descriptor
in stage 6. A missing ray leaves local access unresolved.

### Surface approach to a funnel inside the hull

Start with one open wet component containing both an exposed shelf or valley
and a pocket core. Select the shelf by spatial extent, wall support and access
to a resolved opening. If local flatness is a selection criterion, record its
length scale and tolerance. Identify the core and an entrance section
independently of walker visits. An internal section where a shelf narrows into
a pocket can serve as this entrance. The exterior mouth remains the boundary
at which an excursion can escape.

The [qualified shelf panel](../../docs/content/benchlab/synthetic/surface_shelf_to_core/index.md)
uses verified landing squares, a supplied entrance section and a lowered
core. It preserves the difference between an unrestricted connection
and a wall-following path and reports the competing walk outcomes.

1. Divide the exposed support into identifiable patches. Start the probe
   center on the solvent side of each patch, inside the atomic-center hull
   $H$. Test for a path to the core that stays in the finite component.
2. Test the stricter geometric question. Until first crossing the entrance,
   require a path within the near-wall layer $0<c(x)-r<\delta$ for a declared
   thickness $\delta$. Use the full connected free space after entry. Cutting
   a wet node down to this layer can split it. Check continuity inside each
   clipped region as well as across the face patches. If the proposed route
   follows a particular wall, verify contiguous wall support where nearest
   atoms change. A shortcut onto an opposing wall has its own interpretation.
3. For each starting patch, record a path, a separation certificate or the
   unresolved extent. For the stochastic study, measure success and time to
   entrance and to core, retaining detachment and ocean escape as separate
   outcomes. Repeat for stated probe radii and layer thicknesses. [Walk law and finite strip control](probe_thermodynamics_and_kinetics.md#surface-approach-to-a-pocket-inside-the-hull)

**Acceptance.** The [tapered tube](../../docs/content/benchlab/synthetic/conical_channel/index.md)
provides independently reachable axial anchors for checking entrance and core
membership. A shelf-to-core claim needs a fixture with an independently
identified exposed shelf. Compare a shelf connected along the wall with one
whose route to the same target requires leaving the layer, and keep an open
flat control with no pocket. Report the measured portion of $H$ and the
starting law. A region of molecular surface outside $H$ is outside this study.

## 5. Locate junctions and test which routes depend on them

Compute a hop-distance field from each opening over finite strict regions.
Group connected regions at equal distance and retain ties, incidences and
cycles. Locate a candidate junction as a region and count corridors crossing
a surrounding band of specified physical width. Record each arm, its destination
and its support. Declare the location tolerance and band widths before comparing
with held-out reference paths. Hop counts alone supply neither length in Å
nor physical sections perpendicular to the route.

### Depth merge tree at a fixed radius

On one strict region graph, seed every region incident to a resolved mouth
at depth zero. A multi-source breadth-first search gives $d(v)$, the fewest
interior hops from $v$ to any mouth. For each integer $k$ in descending
order, find the connected components of $\{v:d(v)\ge k\}$. Record where
deep components first join and which regions and patches connect them. For
two deep anchors this level is the greatest minimum depth along any path
between them. Process equal-depth regions together, retaining connected
plateaus, simultaneous joins and alternative passes at the same level.
Check that a cut of the tree at every represented $k$ recovers the connected
components of the induced graph at that threshold.
Compare with the existing `local_capacity` groups of *equal* depth. A sealed
component has undefined ocean depth. The local policy's stored zero convention
must not manufacture a core there. [Current depth convention](../../docs/content/dfnd/hierarchy_and_paths.md#topological-depth) · [Merge trees of scalar fields](https://doi.org/10.4230/LIPIcs.SEA.2026.6)

**Bottom-up study.** Place the mouths at the top and let deeper regions
hang below them. Raise a horizontal cut from below the deepest region
to the mouths of one finite wet component at a fixed probe. At each
height retain all regions at or below the blade. Record every birth
plateau, the growth of its component
and all the children of a simultaneous merger. Keep the two-dimensional
readouts on the same graph. In the dendrogram the vertical axis counts
hops. In the second plot give each original region one column, arranging
the columns by tree membership. The width of each connected band at a
given level counts the active regions it contains. Recover the underlying
region and crossing IDs. Keep all tied maxima visible.
The same tree can hang from its trunk like a root system in three
dimensions. Keep height equal to minus the hop depth, let the reader
raise the cutting plane and rotate the tree, and label the horizontal
positions as a drawing choice. Use the original regions for a molecular
view of a selected branch.

Test a graph with maxima at 14 and 12 hops that meet at 8. Use the four
frozen side-arm states to ask whether an emerging peak or a growing group
contains the independent distal point. Build the full tree before locating
that point. Compare the through channel that survives closing both windows,
the corresponding enclosed void, the Y and the bent channel. A peak in
the bend or return passage tests the specificity of a blind-arm interpretation.
The [executed study](../pending_proposals/dfnd_channel_junctions.md#raising-the-cut-through-a-wet-component)
matches both one-window side groups at a recorded cut and supplies a
count-preserving diagram and the original contacts for every merger.

**Graph acceptance.** Reuse the five-node tube at 0.8 Å. Keep the positions
in the same order along X and plot depth in hops on Y. The profile is
$0,1,2,1,0$. Its depth dendrogram has a single branch starting at the throat.
The radius dendrogram has two chamber peaks. On the physical dumbbell, both
enclosed chamber anchors at 2.2 Å must report undefined ocean depth.

For a positive saddle control, start at one mouth, take one step to a junction,
then two steps along each of two blind arms to their tips. The superlevel sets
have two components at $k=2$ and one at $k=1$, joined at that junction. Recover
the same tree when node order is reversed. Include a flat connecting band whose
entire support can be recovered. Retain the mesh identity. A refinement can
change hop counts even when the underlying passage is the same.

**Surface acceptance.** Deliver the depth dendrogram alongside its recoverable
three-dimensional supports. To identify a saddle *between surface depressions*,
freeze a control with two known depressions and a connecting pass on a specified
wall surface. Map the two basins and the joining band onto adjacent wall patches
and compare their locations with the independent surface reference. Include a
control in which a free-volume shortcut connects the basins away from that
surface pass. Such a join supports a volumetric depth saddle only. A broad or
unresolved pass retains its band and uncertainty. Stage 4 supplies the wall
evidence for deciding how much surface relief this observation describes.

### Boundaries from crossing graphs

Under [#179](https://git.uibcdf.org/MolI/topomt/issues/179) separate
the information available at one radius from the evidence in a family
of graphs. Keep supplied terminals explicit. Mouth supports come from
the DFN. A core or branch selected by a spatial anchor needs its own
automatic detector before the full procedure can be called graph-only.

1. **One finite graph, two terminal sets.** The
   [first measurements](../../devtools/benchlab/graph_boundaries.py)
   compare hop fronts, minimum cuts of crossing multiplicity and
   exact potentials. Preserve equivalent cuts. A midpoint can match
   a symmetric throat even if all longitudinal links carry identical
   current. Voltage and the corresponding first-passage probability
   solve the same equations. Report flux and effective resistance
   separately and never count the two interpretations as independent
   votes. Compare costs on captured graphs separately from DFN construction.
2. **Choose radii from connectivity events.** The
   [adaptive search](../../docs/content/benchlab/synthetic/two_chamber_tube/adaptive_throat.md)
   now brackets the first loss of communication on both four-ring
   controls and the five-ring transfer. The rule was frozen before
   transfer. The larger probe from the initial experiment leaves
   the longer tube connected. The selected probe recovers both
   sides. The [four competing closures](../../docs/content/benchlab/synthetic/two_chamber_tube/mouth_competition.md)
   verify both orders, equality and a split hidden between two samples.
   A missing mouth at the upper probe leaves the order open. Keep the
   three abstentions in this experiment. The [second pass](../../docs/content/benchlab/synthetic/two_chamber_tube/closure_refinement.md)
   adds at most eight graph queries only for the jump from one region
   with two mouths to two regions with one surviving mouth. It recovers
   both orders on the matched narrow intervals. Treat unresolved
   ordering and ambiguous mouth identity separately. Exhausting the
   budget cannot establish equality.
3. **Transfer the partition.** Track every surviving larger-probe
   region back to its containing open region. A unique carrier works
   for the paired tubes. On the [six-carbon gates](../../docs/content/benchlab/synthetic/separated_gates/region_transfer.md),
   a witness in each larger-probe region establishes local containment.
   Both B and D have descendants on distinct sides. Keep such transitions
   separate from extinction and from a single owner with several
   descendants. The [paired mesh experiment](../../docs/content/benchlab/synthetic/two_chamber_tube/buried_split.md)
   combines this transfer with the two-mouth search. The same physical
   separation crosses two links in one mesh and splits one region in
   the other. In the second mesh even the full set of 26 projected
   adjacencies misses the closure. Preserve terminal identity by
   disjoint hull triangles where supported. Require independent
   checks of local inclusion and physical owners before interpreting
   cut costs on a changed mesh. In the late tube the geometric bound shows that
   node 15 disappears exactly at separation. Finer sampling cannot
   provide a surviving descendant. Keep this node undecided and
   preserve both incident links. Retain the two-offset window
   losses as a separate challenge. Compare errors and abstentions
   on the nonterminal nodes before measuring volume.
4. **Test additional information only where needed.** The staggered
   chamber [five-mesh comparison](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_mesh.md)
   gives a free minimum of two in all ten arm comparisons. Both the
   whole-footprint cost preference and the walk with two starting
   laws can reverse while physical access is fixed. Keep both as
   graph descriptors. Neither qualifies as a placement rule. The
   [physical measurements](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_measures.md)
   compare fixed boxes with moving footprints. Weighting crossings
   by free area, including seams, stabilizes the cut but places E1
   inside on every mesh. The [fixed sections](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md)
   remove one reversal for the area walk. Changing the interior mesh
   can still reverse E1 with the physical starts and planes fixed.
   Keep first crossing and later arrival as different observables.
   Compare closure intervals as a separate diagnostic
   of a passage. A maximum probe radius is a
   bottleneck along a path. Summing such radii across a cut would
   require a separate model. Retain coordinate-based sections as
   independent diagnostics until a spatial estimator is registered.
5. **Check what defines a window.** Keep a local narrowing and the
   transition from chamber to arm as separate roles. The [construction
   audit](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md#how-much-does-the-reference-tell-us)
   finds four distinct interiors in the tighter geometry after both
   attachment and local tests. Identify independent evidence for a transition that
   persists when a distal throat changes. A synthetically assigned
   label can remain useful for testing a proposed convention even
   when several interpretations fit the geometry. Retain those
   alternatives explicitly. Test any new convention on a held-out
   geometry and the offsets before considering public registration.
   The [matched shape study](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_shape.md)
   distinguishes an elongated slot from a balanced section, but
   three identical contours give no local preference. A single
   asymmetric wall edit moves the prediction. [Equal lengths on both
   sides](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_sides.md)
   recover both asymmetric windows at one probe diameter. In the
   extended chamber, tightening the distal throat changes the chosen
   plane without moving the window. Even a stable choice at three
   lengths can select an internal neck.
6. **Measure what the admissible cuts share.** For the four original
   east/north combinations, retain the alternatives before and
   after the local tests. Intersect their chamber supports and
   compare with the union. Carry through arm attachments, the
   ambiguous spans and their bounded volumes. A union can contain
   incompatible choices. Keep the actual set of partitions and
   identify which admit each span together. Verify a single
   admissible cut as a control and check the five meshes at
   fixed physical support. These bounds depend on the chosen
   candidates. Do not infer a unique boundary or assign a
   probability to each alternative by counting partitions.
   The [volume comparison](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/cut_membership.md)
   now covers both models, all twelve attachment-preserving
   alternatives, the single-cut tube and the five meshes. The
   tighter center retains 19.483 Å³ across all twelve, with 19
   to 24 wet nodes. Here the planes respect every wet carrier.
7. **Test a plane through a wet region.** Reuse the two throat-first
   controls in the [paired four-ring study](../../docs/content/benchlab/synthetic/two_chamber_tube/buried_split.md).
   Fix the same physical throat plane on both meshes. Compare
   volume on each side before separation and at the first
   certified separated probe. Keep the contribution from each
   wet region to each side. Require overlap with independently
   checked volumes on both meshes, conservation for each region
   and recovery of the corresponding exit on each side. Preserve
   the parent with two descendants and test both contributions
   separately. Treat this as a check of a supplied partition.
   Choosing a chamber window remains a different question.
   The [paired study](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md)
   meets the [acceptance tests](spatial_characterization_itinerary.md#calculation-and-acceptance)
   on all twelve observations. Only the modified mesh needs partial
   node volumes at the connected probes. The [signed moments](local_moments.md)
   also agree across meshes. Compare centroids and spreads before
   deriving checked routes on the same supports.

Further options include removing links to measure bypass costs,
finding connected communities across scales and following component
splits as a crossing threshold rises. Require a specific unresolved
case and a control for mesh sensitivity before adopting a new score.
These are candidate analyses within stage 5, with stage 6 responsible
for deciding what a reader can interpret in `Topography`.

### Corridor and route tests

#### From mouth fields to local junctions

For a channel at a declared probe radius, the result sought is a map of
connected junction regions and their incident corridors. A corridor can end
at a mouth, a blind end or another junction, or rejoin a previous corridor.
Retain each original wet-region ID, its physical crossings and all hull patches
of each mouth. Save a graph-only baseline. In the [spatial comparison](spatial_characterization_itinerary.md#5-locate-and-review-motifs)
allow the detector to use atomic coordinates and measured geometry.
Keep evaluation landmarks and independent labels hidden in both runs. The
following procedure is proposed under [#179](https://git.uibcdf.org/MolI/topomt/issues/179).
The [Y readouts](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#do-the-three-arms-behave-like-corridors-with-one-gateway)
are measurements on an existing case.

1. **Find where a choice of route changes.** For each entry mouth $s$, compute
   distances on the original graph. Under equal or increasing distance from
   $s$, label each region $v$ with the set $R_s(v)$ of other mouths it can
   reach. All members of a connected equal-depth group have the same set.
   Contract these groups for this reachability calculation and propagate
   destination sets from greater to smaller depths, including exits on the
   group itself. An empty set identifies a trap or a path leading only to
   traps. Along any admissible edge the set can only shrink. For example,
   alternatives $\{B\}$ and $\{C,D\}$ indicate a possible first division.
   A subsequent choice between $\{C\}$ and $\{D\}$ indicates a possible second division.
   Keep the original shared-side regions, crossing patches, direct absorptions
   and any overlap between destination sets. Resolve probabilities and counts
   on the original regions. Reachability itself requires no sampling.
2. **Check whether the proposed arms behave like corridors.** For remote
   mouths $i,j$ compare $d_i-d_j$ and $q_i/(q_i+q_j)$ along an arm. Here
   $q_i$ is the probability of first exiting through $i$ in the unrestricted
   equal-patch walk. If every route from the arm to either mouth passes
   through the same gateway, the common distance to it cancels and the
   probability of first reaching it cancels. Both quantities are constant
   under that assumption. Report their ranges, with an undefined conditional
   probability when the denominator is zero. Multiple gateways can give
   similar ranges. Compare the original regions, the competing entrances
   and the transition edges before interpreting a narrow range.
3. **Test degree and bypasses on the full DFN.** Collect connected candidates
   where alternative routes diverge. Keep disjoint candidates separate. For
   each, choose inner and outer graph distances in advance and count distinct
   corridors crossing the band between them. Record their original edges,
   destinations and any subsequent rejoining. Repeat over the declared widths
   and from the entries that reach the local event. Restore every pruned
   region and remove just the proposed junction support in a copy. Preserve
   the complete mouth supports. For each pair of mouths, report disconnection
   or the change in shortest distance and the regions on the bypasses.
   A local fork can retain a more distant bypass. Two terminal mouths alone
   supply no competing remote exits for this test, so a blind side arm needs
   a separate interior terminal or tip control and a corridor continuing to it.
4. **Describe the supported region and its uncertainty.** Record the parent
   channel, candidate regions and connecting patches, local degree, arm
   destinations, accessible volume and tested scale. For a uniform hard probe,
   sum the disjoint volumes over an arm or junction $S$ before reporting
   $\Delta F_{S,\rm ref}/(k_BT)=-\ln(V_S/V_{\rm ref})$ relative to a declared reference.
   Record an injected walk's visit profile separately with its starting law.
   Report ambiguous arms, bypasses and junctions that merge at the available
   scale. A chamber with several windows also needs independent cross-section
   or wall evidence. Reserved spatial landmarks and validator certificates
   evaluate each prediction after inference.

The [graph controls](../../tests/test_channel_mouth_sets.py) fixed in
`e4491c3` recover one degree-four vertex in the four-way tree and two
degree-three vertices in the paired-Y tree, from each of the four entries.
The same set propagation reproduces every region label of the atomic Y
from all three entries. A connected level can share two exits while its
individual regions each offer only one immediate commitment. A blind tip
can have an empty set under every entry.

Freeze an independent atomic unequal-arm control. The two four-mouth
atomic geometries now recover the expected single degree-four support and
the two degree-three supports with a traversable corridor between them,
at the first qualifying detour widths. Record when widening the bands
merges the pair. At insufficient separation allow an unresolved pair. The bent two-mouth tube
must retain its single passage despite a balanced midpoint. A blind arm, two
routes that rejoin and a chamber with several windows test what can be
inferred beyond exterior destinations. The [matched two-mouth controls](../pending_proposals/dfnd_channel_junctions.md#a-blind-arm-and-a-return-passage-with-two-exterior-mouths)
now qualify the window-closing intervention and the difference between
simple through routes and uphill access. Local degree, the spatial extent
of a tip and automatic circuit assignment remain open. Keep the route-choice descriptor
available independently of qualification of a spatial junction motif.

**Junction tests.** At 2.4 Å locate the three-arm junction of the Y tube and
match each arm to its known corridor, using the reference origin and paths
only for evaluation. At 1.4 Å retain the bent tube's through-passage without
introducing a fork. Preserve the independently verified circuit in the toroidal
void on its stated support. Before claiming general degree or blind-end detection,
qualify an unequal Y, a four-way crossing versus two nearby Ys, a blind side
arm and a chamber with windows. Record any unresolved scale. [Junction study and controls](../pending_proposals/dfnd_channel_junctions.md)

The frozen Y experiment recovers the three terminal openings and misses
the registered spatial criterion. The bent control passes at every tested
width. Keep the original observations when evaluating a subsequent estimator.
[Y and bent-channel measurements](../../docs/content/benchlab/synthetic/branched_tube_y/junction.ipynb)

**Route tests.** Virtually block every patch spanning one supported physical
section in a copy of the graph. Compare destinations, openings and, when
available, volumes before and after the cut. Test a passage with an essential
throat and one with an independently verified bypass. Verify that the original
query still returns its original routes. For two fixed endpoints in the helical
tube, reproduce checked routes at 1.4 and 2.2 Å. Their lengths are upper bounds.
A shorter optimum at the smaller probe requires an upper bound below a proven
lower bound at the larger probe. Report disconnected and unresolved pairs
separately. [Helical tube](../../docs/content/benchlab/synthetic/helical_tube/index.md)

The [first fixed-point trials](point_passage.md) reproduce the joint
cut and the individual bypasses on the lattice. The returning arm
passes a separate main-route blockage test. These trials measure
reachable regions and surviving opening patches. Keep volumes,
spatial path lengths and winding on their respective supports.

### Shared Delaunay edges of distinct wet components

At one frame and probe radius, the tetrahedra supporting two disconnected
wet components can share a Delaunay edge. Their gate patches can also lie
on triangles incident to that edge. Here an edge is the geometric segment
between two source atoms. A walk edge in the DFN
already denotes traversable incidence between wet regions. The new question
is which features or components lie on different sides of the same molecular
support, and what happens to that relationship as the probe shrinks.

1. **Build the incidence record.** Key each Delaunay edge by its unordered
   source-atom pair at this mesh. Collect its incident tetrahedra, their wet
   regions and component keys, and any incident face patches. Preserve all
   owners when three or more components have the same supporting edge. Keep
   contacts between motifs of one component distinguishable from incidence
   involving distinct components.
2. **Locate the physical support.** Parameterize the segment between the
   two atoms and intersect it with all probe-expanded atomic balls. For each
   remaining free interval, identify which incident regions actually reach it.
   Distinguish a shared carrier with a covered edge, separated free intervals,
   closure contact at the excluded threshold $c=r$, and unresolved ownership.
   Two regions that approach the same point with $c>r$ have a connected free
   neighborhood there inside the convex hull. Conflicting component labels in
   that situation warrant checking the partition before interpreting the pair.
3. **Compare across radii.** Retain a component-to-edge incidence table and
   its spatial support. A bipartite graph can display the components on one
   side and the shared atom pairs on the other. Each link records incidence
   with that support. Trace the same atom pair and chamber anchors at smaller
   probes. If the components merge, test
   where the first passage opens. It can open elsewhere while the recorded
   edge stays covered. Traversal, escape rates and geometric connectivity
   continue to use the verified wet graph.

**First acceptance case.** In `separated_gates`, faces AB and BC both contain
the edge between PDB atoms 1 and 2. Its length is 4 Å, so every point on
it lies within 2 Å of an endpoint. The carbon radius is 1.70 Å, giving an
edge clearance of at most 0.30 Å. At 1.4 Å the two gate regions belong to
distinct finite wet components. At 1.0 Å their verified detour connects them
while this same edge stays covered. Recover the shared atom pair at both
radii and the distinct component owners only at the larger one. Include a
negative control whose carriers share just one atom, and separate controls for
disjoint reachable intervals and threshold contact before assigning those labels
to molecular examples. [Six-atom coordinates](../../topomt/data/systems/synthetic/separated_gates.pdb) · [Gate-to-gate path and barrier](../../docs/content/benchlab/synthetic/separated_gates/system.ipynb)

## 6. Review and deliver each result

**Completed on the declared static panel, 22 December 2026.** The
[closeout](stage_6_closeout.md) records the family decisions, preservation
of the wet and dry graphs, and bounded measures from the public feature.
Ambiguous nonaxial windows now return their common, possible and
disputed chamber extents. Automatic selection and wider feature admission
retain separate scientific criteria.

**Channel motif delivery, 21 December 2026.** The [public query](public_channel_motifs.md)
infers a junction, linked forks, a crossing or an interior side arm
from its registered Channel on the declared support. Motifs retain the
captured frame, local extent, original mouths and admitted alternatives.
The broader chapter also covers depth and capacity cores, saddles,
confinement and dry-side interpretation. It retains those separate
scientific and public-delivery checks.

**Layer passage delivery, 21 December 2026.** The [registered evaluation](public_layer_passage.md)
checks noncoplanar and overhanging walls on supplied levels. It separates
section closure, cap passage and the full finite graph. Named separators
retain their free gaps and the basin points that reach each gap. The
layer result supplies sectional and capped connectivity for the wall
event and catalogue reviews.

**Wall-event delivery, 21 December 2026.** The [public wall-event query](public_wall_events.md)
locates exposed contacts on a named separator, including opening and
closure of noncoplanar wall gaps. It retains limiting source atoms,
coincident candidates, exact window limits and the sectional evidence
from the neighboring bands. The [separator inference](public_wall_separator_inference.md)
uses supplied basin tracks and delivers wall-pass motifs when both the
selected plane and the contact-to-gap correspondence qualify.
It keeps the sectional observations of ambiguous walls.

**Partial delivery, 14 December 2026.** The [nearest-opening profile](feature_depth_and_sections.md)
is available directly on a strict parent. It preserves ties, locations,
query and physical openings independently of mouth registration.
Recovering a full depth plateau or a depth saddle still needs the
component tree. The [single-opening review](feature_depth_and_sections.md#continue-beyond-channels)
now follows fit, confinement and splitting on the opened shell, well
and groove. The whole-hull test excludes trapping in the latter two
from 1.4 Å upwards. The [whole-component survey](opening_shape.md)
measures the distribution of opening area, curved wall by atom and
shape on the two depressions and narrow tube. The public interpretation
of these measurements and the cube decision are still open.

**15 December 2026, #180.** The [dry components](dry_banks.md) and
[passage controls](passage_banks.md) separate face adjacency, surface
contact and physical exclusion. Preserve the dry graph alongside
the wet graph. Use the tube and groove to check the distinction
between a local detour and lateral escape. Review the contact rule
and catalogue separately before promoting any new descriptor.

For each passing stage, add its input identity, query settings, independent
reference, actual native output and remaining uncertainty to the relevant
BenchLab unit. Run the focused tests through the selected Python and Rust
strict backends where applicable. Check that the original wet components,
opening ownership and dry graph survive. Keep the additional analyses opt-in
while measuring their time and memory separately from construction of the DFN.
Update the status of the corresponding stage here and record the test, evidence
path and commit in the owning study as work lands.

### Read cores and saddles on the parent feature

The [depth motif delivery](tube_core_fields.md#registered-depth-motifs)
qualifies the fixed-probe graph result from the parent. It exposes
local maxima, saddle crossings and one selected depth cut. The
[sampled capacity delivery](tube_core_fields.md#registered-capacity-motifs-and-interior-joins)
recovers capacity and join brackets and finite route witnesses. The
[coplanar wall query](surface_wall_sweep.md#registered-parent-query)
locates tied surface passes and distinguishes a continuous wall
from a detached pair linked through the interior. Exact capacity
peak and throat localization now pass on the
[matched-ring axial controls](public_axial_capacity.md), with
native brackets and two certified paths. Other support geometries
retain separate qualification.

The [axial chamber readback](axial_chamber_motifs.md) delivers
the two clipped motifs from that throat, with their core
association, original mouths and shared interior portal.
Both volumes and the portal area are independently checked.
The [spatial support contract](../topography_spatial_support.md) identifies
each clipped region in the same captured context as the channel. It preserves
the two identities when the clipping plane divides a wet region between them.
The [registered chamber path](registered_axial_chambers.md) uses this
evidence to admit each chamber as an opt-in nested feature and register
its directed containment relation. Wider promotion keeps its own tests.
The [nonaxial incidence experiment](../../docs/content/benchlab/synthetic/chamber_with_four_windows/nonaxial_admission.md)
passes on every candidate in the stepped outlet and its local wall control.
It measures a positive difference between the common and possible extents
and withholds a unique boundary. Any further selection criterion must
discriminate these alternatives without using their reference window labels.

| Proposed native motif | What the reader should be able to recover |
| --- | --- |
| Chamber core by probe capacity | The connected region around a local clearance maximum at a stated radius above its join with a neighboring lobe. Return its spatial support, peak or plateau, joining radius and prominence (peak minus join, in Å), with bounds. If the sweep ends before a join, report the observed interval. |
| Interior passage at a radius-tree join | The regions and face patches that support the first communication between two lobes, its radius bounds and any equally limiting routes. Localizing a particular throat requires spatial evidence. |
| Core by depth | The connected plateau at a local depth maximum on the fixed-probe graph and its extent at a stated depth cut. Identify the reference mouths, mesh, depth and any merge level in hops. |
| Saddle by depth | The regions and patches through which deep basins meet at the recorded level. A surface interpretation also identifies the supported pass on the wall. |

One concavity can contain several cores. Show which field produced each motif
and link each tree branch back to the parent feature and its native supports.
Use the five-node tube to test that the reader can locate both capacity cores
and the single depth core at the throat. Wet-space branches describe where
the probe can fit or travel. Applying the term *convexity* requires a separate
measurement of outward surface relief. A point landmark or a separately
registered public feature would need its own spatial and relational evidence.
[Public feature map](../../docs/content/user/feature_hierarchy_doc.md)

### Catalogue review

**Public section exits, 21 December 2026.** The
[five-milestone panel](public_section_exits_protocol.md) delivers
positive local escape witnesses on the registered parent.
Finite terminal passage and actual hull crossings can coexist with a
separately verified enclosed interval. Keep the orientation, probe,
destination patches and uncertainty explicit. The
[connected-section and slab panel](connected_section_access_results.md)
now checks turns, wider windows and absence of access in bounded
cases. The [slab boundary panel](slab_boundary_results.md) attaches
curved wall areas and structural shore incidence to that same connected
piece. The [route profile panel](route_access_profile_results.md) extends
the same observations across chosen intervals along a verified route.
Freeze how to choose window scales and how to identify terminal portions
of an opening before assessing route-wide localization on new controls.

Review each proposed public interpretation with the maintainer. The
[hierarchy decision](taxonomy_architecture_decision.md#passage-and-confinement)
retains the existing names and opening records. The [paired evidence](lattice_exposure.md)
compares the present `Percolating` and `Channel` results with curved walls,
opening areas and continuous direct escape on a known volume. The
[dry comparison](dry_banks.md) checks the shapes, contacts and mergers
of fully dry components alongside the entire physical obstacle. Use the
[full lattice](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md)
to check passage with one opening and confinement with no native wall faces.
A measured property can stay on the parent. A localized chamber, throat or
junction can remain a native motif. Promoting a public topographic feature
requires a supported identity and an admissible relation that a reader can
recover from `Topography`. If a case exposes a DFND discrepancy or calls for
a catalogue change, preserve the reproducer and pause for discussion. After an
agreed change, verify the public reading example and update the case, the study
and the contracts together. [Public feature contract](../topography_conceptual_contract.md) · [Public reading tests](../../tests/test_reading_topography.py)
