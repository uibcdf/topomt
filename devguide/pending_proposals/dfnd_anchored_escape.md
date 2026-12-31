---
summary: Distinguish local probe fit from the widest route to the exterior on anchored synthetic controls.
issue: https://git.uibcdf.org/MolI/topomt/issues/178
status: partial
opened: 2026-12-06
closed:
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard:
normative:
blocked_by: []
supersedes: []
---

# When a probe can fit but cannot escape

The [29 December direction review](../DFND/wet_morphology_hierarchy.md#direction-and-depth-below-the-openings)
used longer secants to recover local groove runs despite short transverse
steps. It called for a held-out turn or change of width before deciding
what the recovered path can say about the whole feature.

The [held-out unequal-arm turn](../DFND/wet_morphology_hierarchy.md#a-held-out-elbow-with-two-shapes)
now checks the width change on a new lattice. All three windows preserve
the two local observations and the unresolved intervals on one saved
parent. The scope and evidence for whole-feature assignment remain open.

The [spatial comparison](../DFND/wet_morphology_hierarchy.md#the-spatial-reach-of-the-two-runs)
now measures the bands, their common volume and the remainder.
It also finds that a projected band collects space at the far end of
the other arm. Test continuity of measured cross sections before using
a coverage measure to assign shape to a whole feature.

The [witnessed-crossing comparison](../DFND/wet_morphology_hierarchy.md#where-a-traced-chain-falls-short)
now excludes the spurious contribution in both plane layouts.
The refined course still misses a certified clear transverse slice
of the cleft. Compare the next support definition against both controls
before deciding the extent of the local shape or changing a family.

The [transverse-section comparison](../DFND/wet_morphology_hierarchy.md#transverse-support-on-the-unequal-arm-bend)
passes both controls on the unequal-arm bend. Transfer its sampled
continuation rule to independent geometry and review its remaining
space before exposing a general shape assignment. The
[side-recess transfer](../DFND/wet_morphology_hierarchy.md#transfer-to-the-lateral-recess)
qualifies the support rule with a verified neck at two open
probes. The arrangement using only the end planes includes the
recess. An inferred separator is a separate acceptance check.

Stages 1–3 of the [development plan](../DFND/feature_and_motif_development_plan.md)
specify the anchor query, radius sweep and chamber-volume tests. Stage 4
extends the escape test to an open depression.

## What

A pocket with a narrow entrance may accommodate a larger sphere than can pass
through its entrance. A shallow groove may give the sphere an upward escape all
along its length. Measure this distinction at named interior positions before
deciding how much of the parent feature it characterizes.

## How

Fix the atomic centers $a_i$, radii $R_i$ and center hull $H$. For a candidate
probe center $x$ inside $H$, define all-atom clearance and two limiting radii

$$
c(x)=\min_i(\lVert x-a_i\rVert-R_i),\qquad
r_{\mathrm{fit}}(x)=c(x),\qquad
r_{\mathrm{escape}}(x)=\sup_{\gamma:x\leadsto\partial H}\ \min_{y\in\gamma} c(y).
$$

The supremum ranges over continuous paths inside $H$ to any point on its boundary.
With strict free space $c>r$, a probe of positive radius strictly between
$r_{\mathrm{escape}}$ and $r_{\mathrm{fit}}$ fits at $x$ and can move only
within a region disconnected from the exterior.
To identify loss of previously open access, also establish a path at a smaller
radius. Record a region already enclosed at the smallest tested radius separately.

On the DFN, a candidate approximation is the widest path from the anchor to
any opening, maximizing the minimum capacity along the route. Using one
capacity per tetrahedron can admit a route between disconnected local regions.
Test the region-to-patch transitions against all atoms and compare the resulting
bounds with the independent reference before giving a graph value a physical
interpretation.

The same question can be asked between two named interior anchors or two
specified boundary patches. A table of pairwise limiting radii with their route
supports could reveal which destinations share a constriction and which have
an alternative passage. Track the target patches explicitly across any change
of probe radius.

Use the independent validator to bracket escape. A complete traversable path at
the lower radius supplies a lower bound. At the upper radius verify that the
anchor is still free and its entire component has no hull opening. A blocked
candidate path leaves other routes possible. Preserve the model, anchor, length
unit, contact convention, bounds and any unresolved interval. Repeat at other
anchors to localize the confined portion. A volume or fraction requires measured
spatial support, a denominator and uncertainty.

For a chamber between two necks, follow its interior anchor and each entrance
across the same descending sweep. The [chamber study](../DFND/component_motifs.md#following-a-chamber-as-the-probe-gets-smaller)
defines the three radius maps and partitions the volume gained from a mouth
into positions newly able to fit the probe and positions already habitable
that have gained a route.

## Why

| Frozen control | Independent evidence and the question it settles |
| --- | --- |
| [Shell with opening](../../docs/content/benchlab/synthetic/shell_with_opening/index.md) | Escape from the origin is bracketed at 2.009745–2.014745 Å. At 3 Å the origin remains free and enclosed. Can the proposed measurement recover the bracket? |
| [Surface groove](../../docs/content/benchlab/synthetic/surface_groove/index.md) | At 1.4 and 2.2 Å a probe can move 16 Å along the trench and exit upward from its midpoint. Both results contain a one-mouth `Pocket`. These are positive access controls at two radii. |
| [Thin tube](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md) | One two-mouth channel at 1.4 Å gives four enclosed regions at 1.7 Å. Follow the midpoint and retain the other surviving regions separately. |
| [Dumbbell](../../docs/content/benchlab/synthetic/dumbbell/index.md) | The two chamber anchors communicate inside a sealed region at 1.4 Å and lie in separate enclosed regions at 2.2 Å. Their mutual bottleneck answers a different question from escape to the hull. |

## Measured point queries (2026-12-07)

The [internal locator](../../topomt/dfnd/_anchor.py) consumes an existing
single-frame strict DFN. The [regression](../../tests/test_dfnd_anchor.py)
enters through the molecular API and repeats the observations with both the
Python and Rust backends. The shell uses the 66 retained atoms of the
[frozen input](../../docs/content/benchlab/synthetic/shell_with_opening/artifacts/shell_with_opening_v1/input.json),
SHA-256 `3a62da60d3812707f254d7a393f61e9f2f241fa103a9a546afa2d12d1d2b4b77`.
The center coordinates and parent atom mapping agree with the reference.
Each molecular carbon radius exceeds the stored validator radius by one
binary64 step in nm. The regression checks that difference explicitly.

| Position | Probe (Å) | Observed fit and finite-hull access |
| --- | --- | --- |
| Shell origin | 1.4 | Free. One opening on parent atoms 6, 7 and 8. |
| Shell origin | 3.0 | Free and enclosed. Its assigned component has zero openings. |
| Shell origin | 5.0 | The probe overlaps an atom. It has no assigned free component. |
| Shell origin | 2.0097446941252595 and 2.0147446941252594 | Free at both. It reaches an opening at the lower endpoint and is enclosed at the upper endpoint, in agreement with the [independent path and hull cover](../../docs/content/benchlab/synthetic/origin_access_brackets.md). |
| Six-atom gates, $(\pm4,0,1)$ Å | 1.0 and 1.4 | Each gate lies on a patch shared by two tetrahedra. Both gates reach the same component and opening at 1.0 Å. At 1.4 Å each reaches a different component and opening. Points at $(\pm4,0,1.5)$ Å confirm the split inside B. |

The query returns all incident free regions and face patches, the owning
finite component and its reachable openings. An empty opening list records
proved enclosure. Contact, overlap, an exterior point and missing membership
have distinct evidence and supply no such list. The exact fit decision also
includes atoms beyond the vertices of the containing cell. A connected
incidence result gives no path length or volume. On the six-atom upper
edge, points constructed at one quarter and three quarters of the received
segment identify both incident hull faces. At 1.4 Å each face contains two
different free patches. One binary64 step inward in height retains the
component and removes hull incidence.

### Static radius controls on the dumbbell, pinhole shell and thin tube

The [anchor regression](../../tests/test_dfnd_anchor.py) reuses each mesh at
two radii with both strict backends.

- **Sealed dumbbell.** Use the validator's exact supplied atom coordinates
  and radii and the two frozen chamber centers at $x=\pm6.25$ Å. Both
  centers are habitable and enclosed at both probes. At 1.4 Å they lie in
  the same component, while two other components reach the hull. At 2.2 Å
  they lie in different enclosed components. The independent axis path and
  covered section bracket the loss of internal communication.
  [Input, path and barrier](../../docs/content/benchlab/synthetic/dumbbell/index.md)
- **Pinhole shell.** Use the catalog PDB and the exact rational hull witnesses
  from its [checked reference](../../docs/content/benchlab/synthetic/two_openings_pinhole/reference_v1.json).
  The origin reaches the broad opening at both 1.0 and 1.4 Å. The off-axis
  witness reaches a distinct opening at 1.0 Å and overlaps an atom at 1.4 Å.
  The negative polar axis is blocked at both probes. Matching physical
  positions across probes keeps the mouth assignment independent of local IDs.

- **Thin tube, 3.5 Å nominal radius.** At 1.4 Å the same interior midpoint
  reaches a different mouth at each axial end. At 1.7 Å both ends are
  excluded and the midpoint remains in the validator's enclosed `REG-1`.
  The four reference representatives at 1.7 Å each locate a different
  closed component and all belong to the single channel at 1.4 Å.
  [Frozen PDB and independent reference](../../docs/content/benchlab/synthetic/thin_tube_r35/index.md)

### Fixed probe with uncertain atomic radii

With the ideal tetrahedron's full-precision centers and independently
variable atomic radii of 1.68–1.72 Å, the centroid always reaches the hull
at 1.30 Å and always remains enclosed at 1.40 Å. At 1.35 Å both open and
enclosed models are admissible. At 1.54 Å only residence changes, and
at 1.60 Å the centroid is excluded throughout. Both strict backends agree
with the independently verified power-cell inventories and point locations
at all ten extreme models. The [executable study](../../tests/test_benchlab_radius_bounds.py)
also distinguishes losing one designated facet from losing all exits.
The [case table](../../docs/content/benchlab/synthetic/regular_tetrahedron/index.md#how-much-does-the-choice-of-atomic-radius-matter)
uses a separate atomic-radius experiment on the same four ideal centers.

### The order of interior and boundary events

The [two-chamber tube](../../docs/content/benchlab/synthetic/two_chamber_tube/index.md)
adds a case with open terminal mouths and a tighter interior throat.
The versioned input, analytic thresholds, four independent complete
partitions and three segment checks per probe were committed in `85bbc59`
before the DFND comparison. Both backends locate every chamber and mouth
at all four cuts. From the left anchor the local fit limit is about 3.03054 Å,
the route to its own end closes between 2.78 and 2.85 Å, and the routes
to the right chamber and far end close between 2.15 and 2.20 Å.

The [sampled tree tests](../../tests/test_probe_radius_tree.py) preserve both
terminal openings through the interior join. In the six-atom gates the two
openings also merge. The asymmetric dumbbell yields an interior connection
at 1.4 Å despite its blocked straight segment. These controls cover the full
declared finite graph at each cut. A path threshold from sparse samples
retains its bracket, and a free point in a mouth witnesses just that point
unless a separate geometric argument covers the window. The open part of
this issue also covers spatial extent and volumes.

### How much room acquires a route to a mouth?

The [shell notebook](../../docs/content/benchlab/synthetic/shell_with_opening/access_volumes.ipynb)
records 119.9340 Å³ open at 1.4 Å, 9.8284 Å³ enclosed at 3 Å, and zero
habitable volume at 5 Å. In the 3 to 1.4 Å step, 110.1056 Å³ of the
gain becomes habitable and the remaining 9.8284 Å³ gains an exit. Taking
the origin as target gives zero previously habitable gain. Replaying the
complete hull cover on the exact numerical model proves more than 9.82 Å³
are enclosed throughout 2.02–2.99 Å. The [volume regressions](../../tests/test_probe_access_volumes.py)
also test two coexisting mouths, the open groove and the isolated free
point beyond the reach of the tapered tube's entrance.

The [volume-versus-radius figure](../../docs/content/benchlab/synthetic/shell_with_opening/index.md#how-much-space-gains-an-exit)
adds the 1.80, 2.00, 2.02 and 4.00 Å probes specified in `c908f64`.
A checked origin-to-hull segment exists at 2.00 Å. The complete hull is
covered at 2.02 Å. The corresponding whole-hull accessible volumes are
57.5308 Å³ and zero. Each of the three spatial selections gives monotone
habitable and any-mouth volumes across all seven cuts. Future public
presentation should preserve the choice of measuring support and the list
of atoms that constrained the probe.

Recomputing the three original radii on the whole hull and both halves took
156.66 s with the Python DFN and 160.19 s with the Rust DFN on one CPU.
Both runs gave the same branch volumes. The four additional radii took
272.50 s with the Rust DFN. All three runs stayed below 160 MiB peak RSS.
These times include the common bounded-volume integration. Reading the
saved measurements and changing the plotted section requires no integration.

### Which end first reaches the chamber?

The [sixteen-ball control](../../docs/content/benchlab/synthetic/chamber_with_unequal_necks/index.md)
fixes four spatial sections and two interior neck planes. Both hull windows
stay open throughout the sweep. From 2.36 to 2.32 Å the left end reaches
both chamber halves, gaining 0.7850 Å³ of previously enclosed space and
0.2411 Å³ of newly habitable space. From 1.88 to 1.84 Å the right end
gains 7.7601 Å³ that already communicated with the left and 1.0756 Å³
of newly habitable space. Each vestibule already reaches its nearer end at
the largest probe. The four-cut reference took 8.54 s on one CPU. The native
studies took 4.15 s in Python and 3.83 s with the Rust DFN, including section
integration. The three runs used at most 145 MiB peak RSS.

### Cost of locating many positions

The first implementation scans the mesh for each supplied position and
reconstructs local power supports where the assignment needs them. Before
applying it to many sites per trajectory frame, measure the cost of locating
the points separately from constructing the DFN. A batched locator must
preserve the same boundary incidences and exact-contact decisions.

## What was refuted

The current `local_capacity` ratio of interior radius to widest exterior gate is
a useful screening observation. The limiting step can occur inside a component,
and a second route can bypass a local throat. Conversely, a channel-to-void
transition at a retained anchor establishes loss of all exits for that anchor.
It does not count chambers or prove a distinct neck for each original mouth.

## Scope and exclusions

Use the [path criterion for an open depression](../DFND/component_motifs.md#when-does-an-open-depression-let-every-fitting-probe-escape)
to assess escape over a radius interval. Optical visibility measures exposure
from a specified viewpoint. In the [bent tube](../../docs/content/benchlab/synthetic/curved_tube_120/index.md)
the straight chord is obstructed although the probe can follow the bend at 1.4 Å.
Dynamic trapping and transport rates require additional physical assumptions.

## Acceptance criteria

Reproduce the shell bracket and the stated positive and closed controls from
frozen inputs. Report the queried anchors, free-path or closure evidence and
what remains unresolved at untested radii. Distinguish a localized throat from
the limiting clearance on the best route between specified endpoints. Bring any
proposed `Pocket` or `Groove` refinement to the maintainer with its supporting
region, numerical bounds and a counterexample. [DFN resources and related studies](../DFND/component_motifs.md)

For the first radius sweep, retain the shell's habitable, open and enclosed
volumes over the whole hull. Verify its continuous lower bound and trace
the openings that previously reached a sealed chamber. The four initial
point sweeps, the independent atomic-radius control and the sampled
probe-radius tree have passed their static acceptance criteria. Whole-hull
and section gains on the shell pass. Entrance-specific first access, tied
sections and first-access volumes pass on the unequal-neck control. Stage 4
now certifies vertical escape for every fitting center throughout the
middle 16 × 4 Å footprint of the groove, between the two upper layers, at
every received probe radius from 1.4 to 2.2 Å. A box of volume 0.001 Å³
certifies that the result includes newly habitable positions. Seven DFND
stations reach the same upper opening at both endpoints. The extent
outside the specified prism has no such claim. [Measurements, independent
proof and downloads](../../docs/content/benchlab/synthetic/local_exits_and_walls.md)
[Enclosed-volume control](../DFND/feature_and_motif_development_plan.md#enclosed-volume-across-probe-radii) · [Atomic-radius control](../DFND/feature_and_motif_development_plan.md#access-under-bounded-atomic-radii)

## Whole-hull escape, 14 December 2026

The [new proof](../../docs/content/benchlab/synthetic/blind_well_d6_r6/escape.md)
allows routes in any direction. Every fitting point in the well and
groove reaches the hull for every radius from 1.4 Å upwards. The
clearance test retains every tied candidate site and excludes every
possible interior maximum above that probe. The original shell cover
and path still supply the positive control. A split into two open
components occurs in the well. [Tests](../../tests/test_single_opening.py)
check interior and hull positions separately in both strict backends.
The [cover tests](../../tests/test_escape_cover.py) retain a known trap
and exercise incomplete budgets. Keep #178 open for support and
interpretation alongside the wall comparison in #180. The uniform
radius proof cannot be applied unchanged to heterogeneous atoms.

## Matched closure and fit loss

Both [matched wells](../../docs/content/benchlab/synthetic/matched_well_collar/index.md)
start with one open parent. At the same larger probe one closes
and one stays open. In the uniform well, the lower anchor is
excluded at the exact closure threshold while an interlayer
anchor remains enclosed. The measured public volumes and opening
assignments agree with the independent all-atom reference.
A whole-feature interpretation needs evidence over its support.

The [volume partition](../../docs/content/benchlab/synthetic/matched_well_collar/volume_partition.md)
measures that support for the starting Pocket. At 1.171875 Å
the uniform well retains 20.84% of its initial volume with
ocean access. The collared well retains 18.72% as enclosed
volume. Its upper void later loses all fit while the lower
sibling persists. Fixed denominators and verified inclusion
witnesses separate these observations from fixed-anchor access.

## Open volume and mouth ancestry

The [new groove and shallow-well comparison](../../docs/content/benchlab/synthetic/surface_groove/open_volume_ancestry.md)
reuses that balance on two uniform-radius models whose continuous
escape proofs exclude trapping. Both lose fitting center volume as
the probe grows. The shallow well also separates into two open
descendants. The reference checks the boundary representative for
each opening in both adjacent cuts, so the two surviving outlets
can be linked to their original common outlet by geometry.
An open component split remains separate evidence from closure,
and escape data alone leave the morphological refinement open.

## Entry depth on the two bowls and the groove

The [independent ray comparison](../../docs/content/benchlab/synthetic/open_depression_depth.md)
adds two catalogue bowls to the morphology controls. The deeper
bowl has a greater axial entry depth and comparable x and y spans
at its central measurement position. The groove has an
intermediate depth and a distinctly elongated lateral span.
At 2.2 Å the shallow bowl retains a free off-axis vertical path
despite all 13 fixed roof attempts being excluded. The public
mouth guides the selection of the exact witness. The all-atom
ray and hull checks establish the free segment independently.
For any directional or sparse study, retain the witness coverage,
the geometry of the sampling frame and its unresolved extent.

## Covering one end of the same groove

The [matched groove comparison](../../docs/content/benchlab/synthetic/partly_covered_groove/index.md)
covers the complete upper boundary through x = −3.5 Å and
checks a positive-volume open prism below it. The verified detour
has a minimum clearance equal to the fit clearance at the covered
station. Both strict backends recover one connected parent with one
physical opening at both radii and follow it by spatial inclusion.
The local-capacity query changes its principal shape label when the
roof increases the graph-step depth. Retain this control alongside
the collared well, where a route really is lost before fit.

## Matched bent cuts at different depths

The [two bent controls](../../docs/content/benchlab/synthetic/curved_groove/local_sections.md)
keep the upper opening fixed and test local normals at three
stations with opposing walls. Their vertical entry depths differ by
11.25 Å with the same measured widths. The deep compatibility result
has an occlusion ratio above one. The minimum clearance along each
tested low station's vertical exit equals the clearance at that
station. Keep this exact result scoped to the supplied positions
and distinguish the covered interval of upward access from a global
trapping verdict.

The [automatic frame test](../../docs/content/benchlab/synthetic/curved_groove/inferred_frame.md)
recovers three transverse directions for the matched bent cuts
within 13.62° of the reference. A clear straight sub-chord
corrects the end bias on the straight control. The compact well
retains its mouth without presenting a longitudinal path. Depth
relative to width separates the matched pair and overlaps between
the deep cut and the straight groove. Keep path geometry, exit
coverage and multiscale trapping evidence available together.
Test how the inferred frame represents the already captured
covered groove before using it for a public shape refinement.

## Facing walls and local closure within the deep cut

The [matched wall study](../../docs/content/benchlab/synthetic/curved_groove/opposing_walls.md)
adds a compact well and an elongated trench with identical central
lattice cuts. Their orientation differs despite matching depth and width.
A direct certificate covers 136.8 Å² of projected free chords in the
trench. The local frame recovers transverse orientation on both bent
depressions and misses the covered part of the partial roof control.

At the new deep-cut anchor in the upper interlayer, the exact clearance
limits are 5.850823 Å for any exterior path and 6.074951 Å for fit,
rounded here. The public strict profile reproduces open, enclosed and
excluded samples in that order. This single anchor confirms local
trapping on the deep geometry. Three lower points retain escape whenever
the probe fits. Before considering a catalogue rule, measure the
extent and persistence of wall pairs and enclosure over the parent
support, and challenge the same measurements on independently designed
controls. Morphological promotion still requires maintainer review.

## Continuous wall support and a small trapped remainder

The [extent and volume follow-up](../../docs/content/benchlab/synthetic/curved_groove/wall_extent.md)
certifies wall pairs in vertical bands along the known bent course. A
translation that staggers two opposing spheres removes their common
paired length. In the matched cuts, the wider transverse reach separates
the shallow and deep support intervals. The short reach gives overlapping
bounds. Test a recovered interior course on the partial-roof control
before qualifying the whole feature.

At 5.851 Å the deep-cut centre hull is blocked and the whole remaining
fit volume is enclosed. The volume is 0.02362% of the initial open
volume at 1.4 Å. Independent lattice bounds certify the scale of this
fraction. The already enclosed portions seen at 5.85 Å in the public
query are separate from the anchor that stays open at that radius.
The nine cuts support a local enclosure interpretation. Use radius
interval and original-support fraction jointly when evaluating
refinements on further controls.

## Interior evidence beneath a partial roof

The [covered-groove replay](../../docs/content/benchlab/synthetic/partly_covered_groove/interior_course.md)
adds a route proposed by the interior region and patch witnesses at
both tested probes. It extends 10.5 Å farther in the covered direction
than the aperture course and has 7.50 Å of continuously certified
paired-wall support within the closed roof band. A separate
collision-checked detour terminates on the original public opening.
The comparison supports measuring the walls and access even when the
whole course cannot be observed through its aperture. Qualification
beyond the planar-mouth controls, including scale selection, remains
open.

## A collision-free route can cut across a bend

The [matched course comparison](../../docs/content/benchlab/synthetic/curved_groove/recovered_bends.md)
retains the full interior witness trace and checks each leg against
the independent construction. A bounded shortcut displacement
preserves the well-recovered deep trace at 1.6 Å. The shallow cuts
need better initial interior witnesses for a representative course.
The original observer left the deep cut at 1.4 Å unresolved while
the strict result retained its registered component and opening. Both
corner openings also retain their public identities. Their geometry
lies beyond the rectangular-plane frame. Keep these controls for the
next frame and witness qualification.

## Oblique face frames and inset sections

The [corner follow-up](../../docs/content/benchlab/synthetic/edge_cavity/folded_frames.md)
recovers an exact frame for each carrier plane and certifies both
folds at 1.1 Å. The public owner follows the boundary and interior
paths. The local frames preserve distances within a plane and the
free edge intervals preserve adjacency between planes.

The [shallow cut](../../docs/content/benchlab/synthetic/curved_groove/recovered_bends.md#add-interior-sections-in-the-shallow-cut)
recovers a representative planar course at half a probe radius
inward for both tested radii. The deeper paths and their varying
coverage remain in the record. Transfer of section selection to
curved and folded openings calls for evidence beyond this
parallel-plane test.

## Local wet morphology controls

The [held-out geometry panel and route replay](../../docs/content/benchlab/synthetic/wet_morphology_controls/index.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) infer the
deep route at 1.4 Å on a shallow interior section. Exact clearance
holds throughout the ribbon swept by translating that route to a
depth of 14 Å. In the independent panel, changing bank separation
at fixed depth distinguishes a groove candidate from a cleft
candidate on the declared strips. Insufficient longitudinal reach
and overlapping bounds both produce abstention. A stepped floor
contains one support of each shape in the same open parent.

The matched wells distinguish a sizeable enclosed descendant from
continued access at the same probe radius. A tiny remnant in the
deep bend establishes why a positive enclosed volume alone gives
insufficient evidence for a whole-feature interpretation. Use
coverage of the selected support, retained fraction at each radius
and persistence bounds as separate inputs. Before promotion,
qualify a general support selector and review the criteria with
the maintainer. The current strict catalogue and existing axial
child admission rules remain in use.

## Automatic course and continuous enclosure witnesses

The [automatic support study](../../docs/content/benchlab/synthetic/wet_morphology_controls/local_support_selection.md)
records checked courses from DFND openings, including an exact
inset across the corner folds. At a reach of four probe radii the
narrow and transitional controls have the same longest continuous
paired span despite different depth and width evidence. Preserve
the reach, chart and longitudinal coverage with the measured span.
Use the corner replay to distinguish a positive clearance transfer
from whole-feature geometric coverage.

The new enclosure certificates hold one fixed box free at the
upper radius and prove hull closure at the lower radius. Their
guarantees apply across the full intervals by nesting. The same
argument can use a local closed separator once its coverage and
the initial support of the trapped region are independently
established. That case is the next control before applying the
enclosure measurement to whole-feature refinement.

## Local support with different forms and different access

The [local shape and closure follow-up](../../docs/content/benchlab/synthetic/wet_morphology_controls/local_shape_and_closure.md)
automatically bounds depth and width along the measured courses.
The mixed stepped cut has a qualifying groove-like and cleft-like
run under the same `Pocket`. The transitional cut contains
shorter runs with both aspect orders and remains unresolved.
The shape trial includes a separate check of distances across
the banks and between the terminal walls.

In the two-shaft control, exact segment and separator checks
establish an original common open volume, followed by local
enclosure in one lobe while the other stays open. Record both
the positive-volume clearance witness and the interval of
probe radii throughout which the separation is valid. This
supports a local description of trapping. Decisions about
public shape types, mixed forms and catalogue promotion remain
subject to maintainer review.

## Stability on nearby radii and sections

The [shape stability follow-up](../../docs/content/benchlab/synthetic/wet_morphology_controls/shape_stability.md)
compares the location of each admitted run within one fixed
geometric tolerance at three radii and three interior section
depths. In the stepped floor, both shape names survive at all
settings and only the cleft-like run has a common footprint
across the independently selected sections. The shallower
course can still reach the deeper plane without any part of
its swept ribbon touching an expanded atom. Compare a certified
continuation before interpreting a change in shape location
from independently selected courses. Keep changes in lineage
and genuinely new interstitial voids separate from this comparison.

## Keep clearance, shape and escape observations scoped to their supports

The [fold and roof comparison](../../docs/content/benchlab/synthetic/wet_morphology_controls/folded_and_covered_transfer.md)
uses exact swept-support checks to identify continuous retained
portions of the original course. Its corner control shows a
certified interior route with unresolved transverse width and
interrupted continuation across the folds. The covered groove
retains a complete course through smaller shifts and a detour
to the original mouth. At its reference station, reinstating
the roof both reduces the width on the same section and removes
direct upward escape. Keep those findings alongside the measured
support before reviewing a local `Groove` or `Cleft` record.

### Proposed parent-level shape observations

Expose a collection of local shape observations on the captured
parent. Each observation carries its query scope, source support,
the chart or section used, bounded depth and transverse width
when available, and its certified continuous extent. The initial
admission rule can reuse the tested depth-versus-width intervals
and minimum continuous extent of the BenchLab trial. Keep the
state of the support explicit if the first-wall bounds, opposed
walls or continuity evidence are incomplete. Capture exterior
access and measured detours separately so the reader can combine
them with the shape.

| Control | Result the proposed reader should preserve |
| --- | --- |
| Stepped floor | Two admitted local shapes on one `Pocket` with a boundary in the observed support. |
| Transitional cut | Measured intervals with an unresolved shape. |
| Folded corner | A certified route near the mouth, partial deeper continuation and unresolved transverse width. |
| Partly covered groove | A measured local constriction and a detour to the original mouth. |

A summary may describe several admitted shapes as mixed while
keeping the support and unresolved intervals accessible. Verify
round trips by parent identifier and source support on the four
controls before considering catalogue promotion.

The [parent shape reader trial](../../docs/content/benchlab/synthetic/wet_morphology_controls/parent_shape_observations.md)
passes those four local save and readback controls. The
reader checks both spatial references from the original
capture and rebuilds query quantities at readback. It
retains the qualified shape spans and their explicit gaps,
distinguishes a station measurement from a continuous run,
and follows the roof detour to its original registered mouth.
The trial has separate rejection controls for an independent
capture with the same result key and a reprobe of the same
source. The December 28 review below sets the interpretation to
test before adopting an API or promoting additional findings.

The [fixed-course transfer](../../docs/content/benchlab/synthetic/tapered_oblique_trench/index.md)
adds bounded absolute volumes to the local observations on two bend
controls. It reconciles both partitions and reads both observations,
the uncertainty and the original mouth from the captured parent
through the public partition and route queries. The extra cuts
preserve these measurements when the physical windows are fixed.
The next contract decision is how to supply or discover windows and
represent competing claims on the parent.

The [inferred-window comparison](../../docs/content/benchlab/synthetic/tapered_oblique_trench/inferred_windows.md)
now discovers qualified windows on both bends from an inset in the
rectangular hull face carrying the opening. The volume partitions
preserve both central reference cores and the elbow remainder. The
comparable-width transition supplies the abstention control.
These results qualify a restricted single-face frame. Generalize
the frame and test competing paths and mouths before admitting
automatic windows on protein pockets.

## Local fit, optimal escape and opening ownership on 27 December 2026

The [shape and escape study](../../docs/content/benchlab/synthetic/wet_morphology_controls/shape_and_escape.md)
qualifies the first two controls above. The shallow step has a
10.9375 Å span where an inclined path reaches the local fit limit.
Vertical obstruction alone would suggest trapping at 3.90 Å.
The gap and a point in the cleft candidate also have equal fit and
escape limits despite vertical obstruction at 4.39 Å.

On a neighboring line the four positions halfway between lattice
columns tell a different story. The excess of local fit over best
escape peaks at 0.03792 Å. A probe of 4.58 Å is trapped over a
combined 0.69058 Å, all within the cleft candidate. The transition
cut, whose local shape remains unresolved, gives exactly the same
intervals. A difference in shape evidence can therefore coexist
with identical limits along the measured line.

The finite topology check matched the component and patch assignments
at all 14 cuts. At 4.55 Å both controls have eight mouths, but
only four can be reached from those midpoints in the stepped model.
At 4.625 Å both sampled lines are excluded. Seven and eight voids
remain elsewhere in the respective systems. A reader needs the
position, probe radius, parent and its own reachable openings to
interpret an access result. Keep these observations separate from
the original shape assessment, its extent and its uncertainty.

## Four controls ready for review on 27 December 2026

The [fold and roof study](../../docs/content/benchlab/synthetic/wet_morphology_controls/fold_and_roof_escape.md)
closes the two remaining comparisons. At each point of the folded
line, a normal path to the carrier attains the fit bound. At 1.58 Å
two free intervals on this line communicate off the line. In the
covered groove, all straight exits from the displaced station fail
at 1.40 Å, while a bent route attains the station's fit bound.
Both supports therefore have zero gap between fit and optimal
escape. The fold still lacks width evidence. One station under
the roof still cannot establish local shape over a finite span.

The roof follow-up separates an excluded station from two positions
that change from open to enclosed. At 1.52 Å the complete independent
region and exterior inventory agrees with the two Voids, one Pocket
and one Mouth. Keep the interior point below that mouth as a separate
exclusion control. The floor limits fit there to 1.47410 Å.

Retain local dimensions and uncertainty on their actual
support and attach access results to the tested position, radius and
parent. A usable detour bounds optimal escape from below. Explicitly
record whether the fit bound or another independent upper bound
matches it. The [implementation checkpoint](../DFND/notebook_laboratory_checkpoint.md#27-december-2026-four-controls-for-local-shape-and-access)
records the replays, timings and scope.

## Decision on 28 December 2026

The maintainer agreed that a `Groove` or `Cleft` can stand alone
or be part of a larger finding. Treat the wet component as the source
for that decision. The [hierarchy study](../DFND/wet_morphology_hierarchy.md)
asks when the whole region can take a local name, when a pocket
organizes the access through a groove and when neither part dominates.
Keep this proposal partial. The four controls justify separating
access from shape. They do not qualify a dominance rule or child IDs.

## Strip coverage on 28 December 2026

The [wide cut, narrow cut and well](../../docs/content/benchlab/synthetic/wet_morphology_controls/strip_coverage.md)
retain one region and one exterior opening per capture. At 1.4 and
1.6 Å both end witnesses still reach the roof beyond each extended
strip. The measured wall shape has limited support even when the
span captures most of the volume. Both ends and the middle remain
incident on the same aperture after the original two cuts.

## Access and interior on 28 December 2026

The [well replay](../../docs/content/benchlab/synthetic/matched_well_collar/anchor_ownership.md)
matches the public owner of each fixed position to independent
geometry and the volume of the corresponding descendants. In the
collared well the upper region outlives its excluded midpoint.
Reusing its former display ID would select the lower sibling. Keep
the capture, support and selection radius with every such comparison.

In the [shelf controls](../../docs/content/benchlab/synthetic/surface_shelf_to_core/entrance.md)
two interior stations select the same portal. Blocking it separates
the original region while both sides still reach the same exterior
opening. This also happens after filling the depression. Escaping
from a position, crossing a portal and reaching a target within a
wall layer are distinct tests.

The [checkpoint](../DFND/notebook_laboratory_checkpoint.md#28-december-2026-access-and-interior)
records the independent references and paired checks. Keep #178
partial. The [competing routes under #179](dfnd_channel_junctions.md#selective-closures-on-28-december-2026)
confirm that removing the final route between the two anchors can
leave both with an exit.

The [first reserved recess](../../docs/content/benchlab/synthetic/trench_and_recess/index.md)
retains a fitting center at all four probes. At 1.25 Å that center
is enclosed, the trench center remains open, and the neck point is
excluded by contact. At 1.328125 Å both flanking points are also
excluded, yet the recess survives. Its 32 wall atoms include the
four shared with the approach. The [other controls](../DFND/trench_and_recess_controls.md)
remain necessary before interpreting the shape of the whole.

The [lateral control](../../docs/content/benchlab/synthetic/trench_and_recess/lateral.md)
repeats that ownership sequence. The limits on straight access are
independent of the fixed point's own fit and escape. At 1.09375 Å
the approach from the west end fails on a straight segment but
passes via the middle. The same holds from the east end. Preserve
the starting set, target, path constraint and radius when interpreting
a reachability claim.

## Fixed stations on 29 December 2026

The [larger terminal model](../../docs/content/benchlab/synthetic/trench_and_recess/larger_terminal.md)
has the same fit limit as the small model at the old center. At
the new center it admits a much larger probe. At 1.25 Å that point
changes from excluded to enclosed across the models. The neck still
closes at the same radius. The [live example](../../tests/test_larger_terminal_entrance.py)
checks both captures and the frozen records check both stations at
all four radii. A single fit limit cannot stand in for region volume
or escape.

## Reflected interiors on 29 December 2026

The [paired study](../../docs/content/benchlab/synthetic/trench_and_recess/paired.md)
matches both interior centers on every capture. At the two open
radii both have the same owner as the middle. At contact and overlap
both still admit the center and have different enclosed owners. The
two gate positions are excluded. The three vertical routes retain
the same original opening. These fixed anchors are controls for the
[independent review](../DFND/wet_morphology_hierarchy.md#decision-after-the-four-trench-controls).

## Independent planar review on 29 December 2026

The [new controls](../../docs/content/benchlab/synthetic/slotted_trench/index.md)
preserve a 93.75 Å³ core while the slot closes. The direct exit ends
at 1.25 Å. Each of six displaced routes has capacity about 1.4200 Å,
matching the geometric upper bound. The deep open model has the
same interior wall ordering but keeps an exit. On the shallow model
the course selector introduces a transverse step and the width bound
there follows the long axis. The [diagnostic](../../tests/test_slotted_trench_transfer.py)
retains two unresolved ends and tests the length condition. Discuss
how to estimate direction at this step before revising the selector.
Keep #178 open for automatic support and hierarchy.
