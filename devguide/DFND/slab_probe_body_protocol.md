# Probe-body reach from a selected route window

21 December 2026 · Base `301ef029` · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)

Keep the original strict result and use the connected part of the clipped
probe-center space that contains the declared station. The two caps
constrain the center. The sphere placed at any of those centers can extend
beyond a cap. Keep all target points inside the original atomic-center
hull, using the original wall atoms and dry mesh.

Use two existing controls. For the narrow dense tube at 1.4 Å, use the
central 3 Å axial slab and the verified tube route station at z = 0.
For the four-arm crossing at 0.9375 Å, use the west–east station at
x = 0.04 nm and the slab `0.030 ≤ x ≤ 0.050 nm`. The previous
[wall study](slab_boundary_results.md) provides separate support and
original opening evidence. Retain the earlier distinction between a
confined tube window and a crossing window that reaches two side arms.

Check three observations on the selected piece.

1. Attribute the center wall to expanded atom spheres. Compare its
   atom IDs with the frozen wall panel. Keep the limiting contact
   dimension and a defining point or chord, and verify exact all-atom
   clearance at the approach and the contact construction. Record
   the original supporting wet tetrahedra and atoms separately.
2. Compare structural shore polygons with positive body reach. Use the
   original shore polygons associated with the parent as targets. Keep
   their original IDs, dry tetrahedron and bank and record which have a
   structural incidence within the slab. Positive reach requires a free
   center in the selected piece, a relative-interior point on the shore,
   and an interior point in its dry neighbor, both strictly inside the
   same probe. Check these against the original input and exact cap
   planes. Record targets reached beyond a cap and keep unresolved
   placements explicit when the bounded search cannot decide.
3. For each verified dry placement, scale its dry tetrahedron toward the
   interior witness until all four vertices of the smaller tetrahedron
   lie strictly inside the probe ball. Measure that lower bound exactly.
   Keep the largest positive certificate per dry cell before summing
   disjoint cells. This partial sum bounds the local past-beach volume
   from below. Dry cells without a verified shore placement and the upper
   bound of the swept union retain separate acceptance checks.

Run the two strict clipping backends in `MolI_dev@3.14` on one low-priority
CPU with bounded runtime. Compare the frozen wall and opening identities,
the exact reach witnesses and the original wet, dry and public registry
keys. If an independent construction disagrees with the native geometry,
preserve the case and review it before changing detection or promotion.
