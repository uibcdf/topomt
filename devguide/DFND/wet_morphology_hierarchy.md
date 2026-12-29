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
   assigned extent distinct. Next test the symmetric pair. Verify connectedness,
   exterior patches, internal partitions and competing routes against
   independent geometry before interpreting dominance.
4. **Public projection.** Under [#37](https://git.uibcdf.org/MolI/topomt/issues/37)
   and [#38](https://git.uibcdf.org/MolI/topomt/issues/38), compare
   original and restored supports, units, atom roles, relations and
   unresolved alternatives after renaming and filtering. Check strict
   Python and Rust against the same SciPy/Qhull inputs, including dry
   records. Review independent cases before changing defaults, adding
   an ID or exposing a reader.
