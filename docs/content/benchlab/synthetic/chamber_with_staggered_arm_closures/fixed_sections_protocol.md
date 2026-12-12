# Can a change of destination explain the mesh effect?

Use the five [original meshes](branch_mesh.md), their checked starts
and the [free crossing areas](branch_measures.md). The earlier study
already revealed their outcomes and the costs of removing the two
sections below. This follow-up fixes its measurements before solving
the new walks. It is a sensitivity analysis on a known example.

## Compare two stopping rules

At the open radius of 0.9375 Å, work separately in the east and
north arms of the tighter geometry. Use the two planes perpendicular
to the arm at 2.5 Å (near the center) and 5 Å (farther out).
The first span lies between them. A chamber window marks the
transition from chamber to arm in the authored geometry. A local
narrowing along a passage can occur there or elsewhere. Neither
role determines where a walker must stop.

- **Projected targets.** Repeat the earlier walk to the center
  footprint, the second footprint or the ocean. Retain the two
  footprints for that mesh.
- **Fixed sections.** Stop on the first crossing of either plane.
  Require all wet tetrahedra to lie on one side of each plane,
  including those with multiple free regions. Verify that the
  two sections bound a single connected band containing all starts,
  with no direct hull exit, bypass or projected target inside it.
  Count ordinary crossings and shared seam pieces once. Check both
  section sums against the earlier independent area bounds. Reject
  a geometry that fails these checks.

Keep both archived initial distributions from the 1.337890625 Å
probe, equal starting nodes and uniform free volume in the first
box. The latter holds the physical preparation fixed. Also start
uniformly over the **open** free volume in the same box as a
separate control. Check the volume against its independent bound.
Apply both equal-crossing and free-area weights in each experiment.

## Record the joint outcomes

For each starting node, resolve the first section crossing by its
destination node. Continue from there with the original absorbing
targets. Keep all four combinations of section and target, plus
ocean escape. Require unit probability and agreement of each marginal
with its own direct solution. Check the archived starts and averages.
Use bounded probabilities, rational midpoint checks and a sparse
solution. Keep overlapping bounds undecided.

Report changes under each stopping rule and both directions of
return. In particular, compare east on the two north edits. If
the same physically prepared walk favors opposite sides on those
meshes with fixed sections, changing the target cannot be the
only cause of the reversal. Also report the ratio of near area
to total exit area for a single fully mixed state as a geometric
control. This ratio discards the interior walk.

Only after measurement compare the preference for the near plane
with the registered labels (E1 outside, N1 inside). Report all
meshes and both original preparations. A strict assignment would
require agreement on every mesh. Do not fit a threshold, infer a
diffusion law or change the feature catalogue from these results.
