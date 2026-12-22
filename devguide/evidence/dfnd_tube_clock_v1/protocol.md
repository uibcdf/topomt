# Diffusion and arrival through faces of strict DFN regions

Use the complete `extension_7` square-window passage at its registered
0.4 Å probe as the primary tube. Use the twelve-atom two-chamber tube with
probe radius 13/64 nm as the held-out geometry. This radius lies below its
axial throat threshold and above the bound needed to cover its sides.
In both cases the axial end planes absorb and the surfaces of the
expanded atomic spheres reflect. Work inside the original center hull.
Use a constant diffusivity of 0.04 nm²/ns.

Use five point preparations on the physical axis of the primary tube at
`z = 1/32, 3/16, 3/4, 21/16, 47/32 nm`, in that order. Use the five
held-out points at `x = -15/32, -5/16, 0, 5/16, 15/32 nm`.
Independently verify strict fit and both cap apertures. Report mean time to
either cap, probability of exiting at the high-coordinate cap, and mean
time conditional on each cap.

## Independent reference

Discretize diffusion on a uniform Cartesian lattice with spacings
1/32, 1/64 and 1/128 nm. Keep both physical end planes on the lattice and
all preparation points fixed. At launches with insufficient resolution,
refine without moving the points. Keep a lattice edge only if the entire
segment joining its two centers is free of all expanded atomic balls.
Blocked steps have zero flux. The only absorbing nodes are free samples
on the end planes. Use the finite-volume rate D/h² per allowed step.
Recover the harmonic splitting probability and solve the backward
equations for the time and conditional first moments. Bound the iterative
residual separately from grid variation.

Use a further level of refinement where the last two grids disagree
by more than 3% in mean time or 0.02 in exit probability. Report any
remaining disagreement explicitly. Agreement of successive grids is a
resolution check. It does not provide a certified continuum error bound.

## Strict DFN clocks

Integrate the free volumes of disjoint wet regions and the free
areas of their physical crossings. Preserve region ownership and count
each seam overlap once. For a crossing on a carrier face, use the
perpendicular distance from each tetrahedron centroid to that face.
The coarse clock uses conductance D times free area divided by the sum
of the two distances, or by the interior distance at a hull opening.
Use the exact measured free volume as the storage weight of each region.

For the entry-face model, retain a central state per wet region and one
state on each side of each crossing. Allocate half the regional volume
to the center and the other half to the side states in proportion to
free patch area times centroid-to-plane distance. A side state lies
halfway along that normal distance. Use the same series conductance rule
across the resulting segments. This volume allocation is a declared
approximation. The transient model records the incoming face and
introduces no new inter-region crossings. At a preparation shared by
several regions average their predictions with equal initial weight.
For the entry-face model, a near-end preparation may start in a side
state at its own end if the preparation lies closer to that end plane
than half the corresponding region distance. Use the central state
for the other preparations.

Use the same rules on the held-out tube without fitting coefficients.
Score per-preparation errors and the worst-case errors. For a qualified
result require agreed reference resolution and errors of at most 10% in
mean time and 0.05 in exit probability on both tubes. Compare conditional
times as diagnostics without applying those tolerances to rare events.
Report ranking reversals and preservation of equilibrium mass explicitly.
