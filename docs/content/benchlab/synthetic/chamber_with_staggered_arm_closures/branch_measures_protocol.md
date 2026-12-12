# Can geometric measures stabilize branch placement?

Use all five [registered meshes](branch_mesh.md), the frozen Python
strict DFN, original footprints and open probe of 3/32 nm. The
selection radius stays at 137/1024 nm. Preserve E1 outside and N1
inside as labels revealed after the comparison. Reproduce the open
graph and the two archived start laws before changing weights.
No tuning or automatic feature registration follows from this study.

## Spatial support

Fix a central cube centered at the origin with half-width 1/8 nm.
Use the existing first and second span boxes on both axes, with
transverse half-width 1/8 nm and axial ranges [1/4, 1/2] and
[1/2, 3/4] nm. These are disjoint diagnostics up to boundaries.
The central cube samples the core. It does not define the chamber.

At the open probe integrate each wet node on the full hull and in
each box, including partial overlaps. Separate the disconnected
regions of each split tetrahedron by free witnesses. Check each
such tetrahedron against an independent all-atom reference, or
retain unresolved volume explicitly. Verify the five box totals
independently. At fixed box and mesh report the free volume shared
with its footprint, free volume missed in the box and footprint
volume outside it. Keep the share in other footprints separate from
the share in none. A footprint can extend past its box without a
classification error. Keep the original larger-probe starting
volumes separate from these open volumes.

## Physical crossings

Measure the strictly free planar area of each connected crossing
of the open graph. Use the intersection of the two triangulations
at a coplanar seam. Demand per-patch reconciliation on both sides.
Count distinct parallel passages separately and retain hull exits.
Use exact rational predicates and outward bounds. Require positive
lower bounds for every crossing and verify area on analytic controls.
A complete area inventory is required for the comparison.

## Hold the targets fixed within each mesh

For each arm compare the original crossing counts with conductances
proportional to free area. Use the original center and outer footprints
as absorbing targets. Keep the ocean absorbing. Compare the chance of
hitting the center first for both archived preparations. Use bounded
probabilities, check a second solution, and leave overlapping intervals
or conflicting preparations undecided. Compare free and constrained
minimum cuts with edge costs in square nanometers. Bound each optimum
using lower and upper capacities. Only strictly separated costs decide.
Reject a placement rule unless it gives the correct strict preference
for that arm on all five meshes. Report all ties and reversals.

These are static graph experiments. No time scale or transport law
is inferred. Changing the mesh can change both targets and transitions.
A within-mesh comparison isolates a weighting change. A between-mesh
comparison alone cannot identify its cause.
