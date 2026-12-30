# Infer terminal cuts and enclosed descendants without supplied stations

This study under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#38](https://git.uibcdf.org/MolI/topomt/issues/38) follows the
[supplied-cut checks](trench_ends_protocol.md). Reuse the three open
trench controls and the lateral and reflected paired recesses. The
comparison receives the source spheres and strict captures. Keep the
reference stations, cuts, expected volumes and shape labels out of
candidate generation.

## Find where a dominant exposed course can end

Detect the rectangular hull face containing the single original
mouth. A unique longer tangent determines a proposed longitudinal
axis for this straight, axis-aligned panel. Give no axis on a tie
and no section when the mouth is unavailable or uses multiple faces.
For the regular end-wall diagnostic, require the complete end grids
and atomic walls of the open rectangular construction. Use the
expanded radius and the measured grid gaps to bracket the end of
the roof opening and the furthest possible interior fit. Infer a
plane strictly between those bounds at each end. Check a point
beyond each plane and its detour back to the original mouth with
the all-atom segment predicate. Locate those points in the base
capture. The roof cutoffs and maximal fit bounds are geometric
predictions. They need no course or terminal section supplied by
the caller. Report the extent as a candidate for this construction.

Check the partition on both inferred planes. The center portion
must retain the original opening and there must be positive distal
volume on each side. Multiple pieces in a cap are allowed. Compare
base-radius center volumes and openings with the previous physical
study only within each stated extent. Different valid end cuts can
give different volumes. Keep the local groove, cleft and equality
readings distinct from enclosure and from a whole-feature name.

## Locate descendants first and infer their entrances second

At base radius 0.9375 Å, use the original single-mouth parent. Sample
also at 1.09375 and 1.25 Å on the same mesh. Use exact inclusion
witnesses to identify which new, mouthless finite regions descend
from the original open parent, requiring an open descendant to
remain. For each enclosed descendant, propose source atom layers
along either mouth tangent between its witness projection and the
witness projections of the other descendants. A witness range
generates proposals and does not prove a boundary. Use a maximum of
16 proposed sections per descendant and retain unresolved candidates
when the budget or axis check fails.

Keep a candidate only when the entire hull section is blocked in the
larger-probe graph and it has one positive-area free patch at the
base radius. A connected descendant with a witness on the distal
side of a completely blocked section lies wholly on that side.
Verify the complete base partition after blocking the selected
patches. Require one separate, mouthless piece per enclosed
descendant and one piece with the original mouth. Require positive
remaining volume at closure. Retain equivalent descendants without
ranking them. If several cuts qualify for one descendant, preserve
that ambiguity. Compare the supported cuts, measured volumes and
parentage with the held-out records only after inference.

The test is sampled in radius. An empty candidate inventory at
these radii cannot exclude enclosure at a different radius. The
deep trench's documented enclosure at a much larger radius is an
explicit control for this limit. Keep the current public registry
and DFND defaults. The phase qualifies the source-bounded synthetic
comparison before any automatic public feature admission.
