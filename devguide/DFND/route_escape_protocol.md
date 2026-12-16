# Do transverse rays lead to a side opening or a terminal?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Freeze against `f193f88` before running. Use the [signed-ray trial](confinement_and_percolation_review.md)
as motivation. These four controls were outside that trial. A positive
test needs a free segment to the first hull crossing and its actual
opening. A missing direction leaves the section unresolved.

## Two proposals on the same plane

Use the plane perpendicular to the local secant at the station. For
a straight line the direction itself suffices. For the bend reuse
the previous rounded secants. Before reading a section result, try

1. four transverse rays along both signs of two orthogonal axes. Cross
   the normal with a coordinate axis having the smallest absolute
   normal coefficient (first in x, y, z order on a tie), then cross
   again with the normal. Preserve ties. The roll depends on the frame.
2. independently project each boundary patch witness of the route
   component orthogonally into the section. Shoot from the station
   toward this projection. Retain zero directions as skipped. Keep
   the source opening separate from the physical destination.

Deduplicate identical oriented rays. Compare the two inventories
separately and together. Stop at the first intersection with the
atomic-center hull. Include the endpoint in all strict clearance
checks. Test exact tangency and near-contact, rays through hull
edges, sign and scale, and collisions beyond the hull. Keep terminals
relative to the selected route. Compare with the continuous connected
section from the same station and check the opening identity with
the independent 3D validator and the strict DFN. A transverse ray to
a terminal does not establish a side opening.

## Fixed supports

* [120° bend](bend_sections.md). Use all 34 paired cuts and the
  two selected near-terminal cuts with their recorded positions,
  normals, mouths and checked outcomes. The nearby pocket must never
  supply an exit. An exit on the last mouth is terminal.
* [Three arms](../../docs/content/benchlab/synthetic/branched_tube_y/index.md).
  Use the checked west to east path through the origin at 2.4 Å.
  Test x positions −6, −3, −1, 0, 1, 3 and 6 Å. At the origin
  also select west to north via the same center, with equal secant
  reaches on the two legs. The north ray should pass on the first
  route. Check how the section and terminal roles change on the turn.
* [Crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/index.md)
  and [two successive junctions](../../docs/content/benchlab/synthetic/paired_channel_junctions/index.md).
  Use the west to east passage, center and parallel line at z = 0.20 Å
  with y = 0, at the original probe of 0.9375 Å. Around each named
  junction test x offsets 0, ±0.20, ±0.32 and ±0.40 Å. At zero
  offset expect both branches at the crossing, only north at the
  first junction of the pair and only south at the second.
  Also traverse the crossing south to north at its center.

For the square grids the expanded radius is 2.1875 Å. At 0.32 Å
offset the center ray along a side arm passes only 2.18 Å from the
nearest atom. Raising the start by 0.20 Å should open that direction
since $2.18^2+0.20^2>2.1875^2$. Check a two-segment path from the
center line. At 0.40 Å expect a closed arm. Preserve any failed
forecast and missed path. The parallel lines have the same named
terminal pair, to be checked on the actual hull.

Compare strict Python and Rust on the same model and mesh. Check
all new positive and negative rays with a separate segment test.
Record the cost of preparing and checking rays separately from
opening lookup, reference geometry and model construction. Run
sequentially on one low-priority CPU. No change to DFND, public
feature promotion or the meaning of an opening.
