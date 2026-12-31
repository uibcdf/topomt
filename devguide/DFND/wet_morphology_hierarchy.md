# When does a groove describe the whole finding?

**28 December 2026.** Design agreed after the
[four-control review](../../docs/content/benchlab/synthetic/wet_morphology_controls/fold_and_roof_escape.md#what-do-the-four-controls-tell-us).
This is a study plan for [delivery 2](../topography_implementation_route.md#delivery-evidence-and-transition-to-proteins).
The [current catalogue](feature_catalog.md#concavity-the-negative-space-wet-resident-components)
and registered types stay in force. The decision establishes which
interpretations to test. The rule for choosing between them is open.

## What the reader should learn

At a fixed probe radius, start with one connected wet region and its
physical openings. Keep that source identity when interpreting the
shape. **A type and a role answer different questions.** A `Groove`
or `Cleft` may describe an entire finding. Either can also describe
a localized part of a larger finding. One connected region can
support several findings with no unique principal one.

| Geometry to distinguish | Interpretation to test | What would prevent that interpretation? |
| --- | --- | --- |
| An isolated open furrow or deep slit | One `Groove` or `Cleft` in its own right, with its exterior boundary. | Shape evidence restricted to a short strip, uncertain width or an unexplained second region. |
| A broad approach leading through a constriction to a substantial interior | A `Pocket` with a groove along its approach. A consistent taper can support a funnel motif. | A bypass around the constriction, or several competing interiors with comparable support. |
| A continuous exposed groove with a small lateral recess | A `Groove` with a local pocket candidate. | The apparent continuation fails when the recess is separated, or a different admissible cut reverses the interpretation. |
| Two comparable recesses sharing one exposed approach | Two peer candidates if both extents are justified. Preserve their common approach. | If the boundaries remain ambiguous, report the alternatives on the source region. |

A shape measurement by itself stays an observation. Giving a feature
a more specific name preserves its support. A second ID requires a
separately recoverable extent, a boundary and a supported relation.
A unique principal finding can coexist with unresolved parts. Several
shapes in a concavity do not change its catalogue family to `mixed`.

## How to test dominance

Here **dominance** means that one interpretation consistently explains
the organization of the connected region, including access to its
parts. Test the competing interpretations on the same support.

1. Record which openings each part can reach. Follow the course between
   facing walls and bound depth, transverse width and uninterrupted
   length. Mark gaps, folds, unexplored branches and uncertain boundaries.
2. For a proposed internal entry, remove only its specified free patch
   in the partition test. Check whether the interior still reaches an
   exterior opening through another patch or branch. Compare with
   separating a lateral recess while retaining the throughgoing groove.
   Preserve competing cuts and the space whose assignment changes.
3. Follow matched positions as the probe grows. Distinguish a closed
   region that still admits the center from a position that no longer
   fits. Record a detour as a lower bound on escape capacity until an
   upper bound agrees. One trapped point does not choose a global name.
4. Compare the roles across admissible partitions at the stated radius.
   Use nearby probes as a sensitivity check and report real transitions.
   If the roles exchange under equally supported partitions, keep the
   competing readings. Preserve symmetry between equivalent parts.

Volume, depth, bottom-up trees and walk statistics can inform this
comparison. No scalar cutoff, weighting scheme or mandatory walk has
been accepted. Start with the graph. Request geometry only where it
can distinguish the remaining alternatives. Keep the cost of these
studies separate from a routine capture.

## What a hierarchy must preserve

An exterior `Mouth` belongs to an opening on the hull. The entry to
the interior can be a portal within the region. A narrowing can lie
at that portal or farther along the route. A funnel describes the
approach. None of those observations creates an additional exterior
opening. Keep the original aperture identities even when a public
filter omits their `Mouth` records.

Distinguish the support of the whole finding, the approach and the
interior beyond the portal. A groove can be part of the whole pocket
and lie outside its interior. Report which support supplied each
volume, wall area and set of lining atoms. For a combined measurement
use the union, identify overlap and retain unassigned space. Never
sum a parent and its included parts. If only the interior is localized,
the access route alone does not justify a containment relation to it.

## Order of work

1. **Whole finding or sampled strip.** The [coverage comparison](../../docs/content/benchlab/synthetic/wet_morphology_controls/strip_coverage.md)
   under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) is complete
   on the three development controls at 1.4 and 1.6 Å. Width relative
   to depth distinguishes the two elongated strips at similar coverage.
   The compact well also reaches high coverage without establishing a
   long course. All three retain uncovered ends. Keep the transition,
   stepped floor, fold and roof as abstention and scope controls.
2. **Access and interior.** The [matched wells](../../docs/content/benchlab/synthetic/matched_well_collar/anchor_ownership.md)
   and [shelf](../../docs/content/benchlab/synthetic/surface_shelf_to_core/entrance.md)
   complete the second comparison under #178. A point can lose fit
   while its region survives under a different ID. A full internal
   section can separate two parts that both reach the same opening,
   even when the depression has been filled. Require evidence for
   the extent of the proposed interior and test escape on both
   sides. Preserve the distinction between reaching it along the
   wall and reaching it anywhere inside the hull.
3. **Competing roles.** The [passage study](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions.md)
   under [#179](https://git.uibcdf.org/MolI/topomt/issues/179) keeps
   both parallel wall passes distinct and checks the upper bypass.
   In seven of eight separating cases both sides can still leave.
   On the first of the [reserved controls](trench_and_recess_controls.md),
   the [terminal recess](../../docs/content/benchlab/synthetic/trench_and_recess/index.md)
   loses every exit at each of three alternative cuts. The minimum
   section area selects the central plane within this set. All three
   give the same wall atom sets but assign different areas to the
   four shared atoms. At closure those atoms still line both regions.
   Keep extent, atomic support and hierarchy as separate decisions.
   The [lateral recess](../../docs/content/benchlab/synthetic/trench_and_recess/lateral.md)
   preserves the physical opening, the area and volume bounds and
   the escape outcome at all supplied cuts. The terminal approach
   allows straight paths from both ends, while the lateral approach
   requires a turn from either end. This distinction depends on a
   specified course and target. Use it to compare access roles and
   keep the whole shape undecided. The [enlarged terminal control](../../docs/content/benchlab/synthetic/trench_and_recess/larger_terminal.md)
   increases the interior share without reversing the size ranking
   in any tested cut. Its entrance closes at the same radius. The old
   center keeps the same local fit limit despite the larger volume.
   Compare the same points across models and keep fit, escape and
   assigned extent distinct. In the [reflected pair](../../docs/content/benchlab/synthetic/trench_and_recess/paired.md)
   each cut disconnects its own interior. Its course side contains
   the other end as well. The common slab and the two interiors
   recover every atom's curved wall area. Reflection preserves
   volumes and wall contributions at each end. Retain the tie.
4. **Public projection.** Under [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
   and [#38](https://git.uibcdf.org/MolI/topomt/issues/38), compare
   original and restored supports, units, atom roles, relations and
   unresolved alternatives after renaming and filtering. Check strict
   Python and Rust against the same SciPy/Qhull inputs, including dry
   records. Review independent cases before changing defaults, adding
   an ID or exposing a reader.

## Decision after the four trench controls

These are development results under [#179](https://git.uibcdf.org/MolI/topomt/issues/179).
The [joint check](../../tests/test_paired_entrances.py) follows 16
captures per backend. A single exterior opening persists in all of
them. At the two smaller radii all 30 individual cuts isolate one
interior, including 12 cuts in the paired geometry. Each interior
still fits at the two larger radii and has lost every exterior exit.
The matched off-center cuts bound sensitivity only at the supplied
stations. No automatic search for an entry was exercised here.

| Candidate claim | Evidence in this panel | Decision for transfer |
| --- | --- | --- |
| An open parent has a single principal pocket | The same one-opening inventory precedes either one or two voids. | Keep the inventory and count interiors independently. |
| A narrow section defines the boundary | Three cuts give the same split with different extents. | Retain all three. Report the minimum among them with its sampled scope. |
| The largest interior or a direct approach wins | Terminal and lateral access differ at equal size. Enlarging the terminal room preserves the entry. | Record size and approach separately. Neither test establishes dominance. |
| A second interior requires a second mouth | The open pair shares the same original exit. Each half measured from one cut includes the other recess on its exposed side. | Represent two peer candidates and one common approach in the analysis. No automatic parent selection or extra mouth. |

For the held-out review, freeze independent inputs, roles and
abstentions before running the detector. Include a whole exposed
course, a confined slit, a recess with a necessary entry, and a
case with competing interpretations. The geometric evidence must
justify the expected roles independently of any existing family
label. Where a claim requires a supplied plane or station, score it
separately from automatic detection. For each candidate:

1. Localize the support independently of names or enumeration order.
   Check the opening inventory, course coverage and alternative exits.
2. Record the interior surviving a change of radius, the stations
   that become excluded and the range of extents over admissible cuts.
3. Test whether the role survives all equally justified choices and
   whether the union explains the source. Retain equivalent candidates,
   overlaps and any unexplained support. Abstain on a unique name
   if the evidence does not distinguish it.

These are evaluation criteria for delivery 2. Public registration,
relations and round trips still require the checks in step 4 above.


## Transfer to a slotted trench

The [reserved panel](slotted_trench_controls.md) at `8a883e81`
uses four new models, a rectangular lattice, three fixed radii and
the existing course selector. The [results](../../docs/content/benchlab/synthetic/slotted_trench/index.md)
separate three kinds of evidence. This is a transfer within planar
box geometries. The four inputs become development controls for any
future change to the selector.

* **Access.** At 1.25 Å all six lateral paths reach different hull
  patches in one connected region. The central path terminates at
  contact. At 1.5625 Å no exit remains, with 347.584 Å³ available
  to the probe center. A 93.75 Å³ interior box stays clear throughout
  the interval. The unlipped deep model stays open. A failed vertical
  ray is insufficient evidence of enclosure.
* **Fixed-probe family.** The slotted input gives `Pocket`, `Channel`
  and `Void` in increasing radius order. All six openings of the
  `Channel` lie on the same top face. Keep the physical patches
  distinct. Whether a user should see a through passage, a cavity
  with several windows, or both descriptions is a separate question
  about morphology. Neither patch count nor this geometry alone
  supplies a general decision for that question.
* **Shape.** The central strips reproduce the predicted shallow
  and deep orderings at all three radii. The measured courses from
  the opening recover a full cleft-like run on the deep model and
  correctly leave the boundary case unresolved. The shallow result
  changes with route selection. Both end spans remain unresolved,
  and the widest bound in the middle comes from a transverse step.
  At two radii it exceeds the length of the otherwise groove-like
  run. At the smallest radius the slotted interior is cleft-like
  along its course and also shows subsequent trapping.

**Decision for review.** Keep local shape, escape and the registered
family separately readable. Discuss the longitudinal direction used
for a transverse measurement before changing how it is selected.
A possible test would compare the current edge direction with that
of a longer supported portion of the same path, keeping a real turn
and the fold as controls. Record any boundary interval that the
new direction crosses. A real change of wall direction must remain
visible. Recheck the exact tie, the shallow ends and the exposed
course shared by two interiors. No promotion rule follows from this
panel. Registration and readback of a new class remain open.

## Direction and depth below the openings

The [limited-window replay](../../docs/content/benchlab/synthetic/slotted_trench/index.md#measuring-across-a-longer-stretch-of-the-route)
follows the [specified comparison](trench_course_and_window_protocol.md).
It projects each original span onto a longer local secant, bounds
the same half-depth width and credits only the projected length.
All three scales recover an interior groove run at all three radii.
That result leaves the ends unresolved. Both shallow bent sections
retain the change between their terminal directions. The window of
four probe radii on each side loses the central cleft at the largest probe. Two chords
intersect obstacles and break the run. The equality control has no
supported run at any scale. Keep the full scale comparison through
the next test, with a fresh turn or varying-width course and a fold.
The scope is description of the measured course before whole-feature
assignment.

At 1.25 Å the slot connects all 15 pairs of windows within 0.3125 Å
of the upper plane. The open U at 1.4 Å needs about 5.9169 Å of
descent between its two upper mouths. Both geometries have coplanar
openings. Carry aperture identities and independent evidence for
connection depth into any proposed morphology rule. Lower bounds
require an actual separator or a complete connectivity reference.
These examples support recording the distinction for the reader
before deciding a threshold or altering the registered family.

## A held-out elbow with two shapes

The [unequal-arm control](bent_trench_width_control.md) holds
depth fixed and changes both width and direction. In
[BenchLab](../../docs/content/benchlab/synthetic/bent_trench_width/index.md),
all three window sizes and the original span directions recover
a cleft-like arm and a groove-like arm. Both reach the same
registered Pocket and Mouth. All three windows leave the same
five spans outside the supported runs. The local reader preserves
each run, the unresolved intervals and the original atom indices
after save, readback with a different length unit, and rename.

The observation supports local shape descriptions attached to a
parent. The fold stays a separate applicability control. A public
whole-feature rule still needs an explicit spatial coverage
criterion and controls for trapping and for several openings.

## The spatial reach of the two runs

The [coverage comparison](../../docs/content/benchlab/synthetic/bent_trench_width/coverage.md)
projects the run endpoints of the held-out elbow along the two
fixture axes. The public partition agrees with the independent
lattice bounds for its total volume, opening area, and sector
volumes. At 1.25 Å, 22.38% of the accessible volume lies outside
both bands and 6.64% lies in their overlap. The groove band
reaches 19.17 Å³ at the far end of the narrow arm. These measures
give the reach of the planes, including space far from the
original measured route.

A coverage rule for whole features therefore needs an extent
supported by local cross sections, their connected continuation
and the associated access, including positive evidence for
alternative parts. Keep the overlap and remainder explicit.
Compare the resulting support with the independent strip and
its strictly clear prism before using coverage in a decision.

## Where a traced chain falls short

The [connected-section comparison](../../docs/content/benchlab/synthetic/bent_trench_width/sections.md)
follows each measured run through particular free planar patches.
Both layouts keep the 19.17 Å³ at the narrow arm's far end out of
the groove chain. The groove covers 55.84% of the parent in both
layouts. Adding two interior planes shifts the cleft from 21.02%
to 17.63% and drops the recovered fraction of its clear reference
prism from the whole prism to 49/54. The omitted slice still
connects transversely to the measured cleft line inside a verified
clear box. The added cut makes part of a locally supported section
invisible to a selection based only on longitudinal crossings.

Use this positive and negative pair in the next test. Try following
the connected cross section at each measured station, with an
explicit rule for linking the sections across the next interval.
Require recovery of the known clear cleft prism where it meets the
measured course and exclusion of the groove's far-end false
assignment. Keep overlapping candidates and unmeasured parts on the
original parent when the evidence leaves their boundary open.

## Transverse support on the unequal-arm bend

The [transverse-section study](../../docs/content/benchlab/synthetic/bent_trench_width/transverse_support.md)
uses two fixed station sets on the four- and six-plane layouts.
Requiring a part to appear in all sampled sections of its
longitudinal slab recovers the full cleft prism in both layouts.
The far end of the narrow arm stays outside the groove in all four
trials. A single qualifying section includes that far end in
three trials. The stricter rule gives a 21.02% cleft share and a
55.84% groove share, leaves 23.14% outside the two supports, and
keeps the same registered parent and mouth.

The persistence and connection checks qualify this planar control.
Before accepting a general support rule, transfer the test to an
independent geometry with a competing branch or a changing section.
Track shape, unmeasured volume and original apertures through the
comparison. Keep the unresolved alternatives available for the
public reader before deciding whether they can describe a whole feature.

The [whole-pocket comparison](../../docs/content/benchlab/synthetic/bent_trench_width/extent.md)
adds two different cuts close to the turn. Requiring every
sampled section can still claim part of the far narrow end
when the slab is short, and the two supports can overlap.
Both outcomes occur with either station set. Withholding
support in the two half-probe-radius slabs leaves disjoint
attributions and clears the far-end claim. The reference
prism coverage reproduces. Measure any general rule on a
physically defined interval so changing the volume partition
does not redefine what counts as persistent support.

The [fixed-course transfer](../../docs/content/benchlab/synthetic/tapered_oblique_trench/index.md)
does this for two specified windows in each of two bends. Three
stations select connected free patches on each original physical
window. A finer volume partition reconciles every piece against its
original connected part and preserves all assigned volumes and the
original opening incidence. The interval can be specified and
measured separately from the volume subdivision. The result
qualifies the supplied windows and their spatial readback. Test
automatically discovered windows with missing wall evidence or
competing assignments before adopting a general interpretation.

## Transfer to the lateral recess

The [independent lateral case](../../docs/content/benchlab/synthetic/trench_and_recess/lateral_support.md)
checks the same station sets at 0.9375 and 1.09375 Å. With the
verified neck plane, repeated section support recovers the
entire straight trench prism and excludes the recess at both
radii. With only the two end planes, the recess witness
remains in the part visited by the measured course. The
independently clear approach through the neck fits inside
that slab.

The result qualifies repeated section support on the known
side of a verified separator. It also identifies the need to
locate a useful separator before assigning extent near a branch.
At 1.25 Å, the exact-contact neck closes and the public readback
recovers the surviving void, the open trench and its mouth.
The walls in the two regions retain four shared source atoms.
Keep these geometry and readback controls for a search that
proposes the separator without its reference position.

### Inferred separator and identity across radii

The [inferred-neck experiment](../../docs/content/benchlab/synthetic/trench_and_recess/lateral_neck.md)
recovered the reference plane from the supplied straight course and
augmented the local shape evidence with a full-component cut. Both
open probes isolate the reference recess volume with no original
opening. The two-depression control rejects the low passes with a
surviving bypass and the whole divider with two exposed pieces.

After contact, the same search selects another admissible cut within
the remaining `Pocket`. Its distal piece does not contain the
original recess, which is now a separate `Void`. A fresh farthest
witness cannot propagate recess identity across radii. Review this
case with persistent distal anchors or region lineage before using
the procedure to classify related features at different radii.

### Retaining the same recess at contact

The [recess lineage study](../../docs/content/benchlab/synthetic/trench_and_recess/recess_lineage.md)
connects each of the three cut-defined interiors with its own enclosed
descendant. The exact region and the upper free set remain on the same
side of a fully blocked plane. The fixed interior witnesses are
consistent with that geometric inclusion. Both ends of the paired
trench keep their own identity even though they share a low-radius
component, one physical mouth and equal volumes.

This qualifies the sampled relation for the two fixed models. The
paired roots use verified cuts. Neither their volume nor their
lineage decides whether the course dominates the overall morphology.
Use the local groove and cleft controls when reviewing how the
feature and its subordinate approach should be represented.

### Scope of whole-shape admission

The [slotted-trench admission checks](../../docs/content/benchlab/synthetic/slotted_trench/whole_shape_admission.md)
measure the longitudinal slab that contains each certified strip. At
0.9375 Å it covers at most about 78% of the corresponding parent.
The terminal parts remain outside the shape measurement. Exact
interior clearance maxima explain why the deep and equal-depth
controls can trap a probe while the shallow control cannot. Use
the distinction between local shape, physical extent and escape
when reviewing a public name. The [static gates](static_projection_gates.md)
record the outstanding acceptance work.
