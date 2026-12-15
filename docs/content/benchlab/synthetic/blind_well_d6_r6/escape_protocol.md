# Can a larger probe get trapped between two open observations?

## Decision before the experiment

Use the [opened shell](../shell_with_opening/index.md) as a positive control
for confinement, then study the [shallow well](index.md) and the
[surface groove](../surface_groove/index.md). At 1.4 Å the strict DFND query
registers one `Pocket` with one `Mouth` in each. The well splits at the
larger observation. The groove has an upward escape proof on a central
prism. These observations predate this test.

**Test the entire closed atomic-center hull.** Can a probe that fits lose
all routes to its boundary at any radius from the received 1.4 Å up?
Keep atomic balls fixed. Contact excludes a probe. Treat radii where no
position fits separately. Use the same model of the exterior throughout.

## Controls and stopping rules

1. Retain the shell's origin, published escape bracket and 3 Å enclosure.
   For the well retain the axial point at 6.4 Å. Also follow both independent
   2.2 Å region representatives at both sizes. For the groove use the
   midpoint at 5.5 Å. Record the first atom or free hull on the six Cartesian
   rays from each fitting station. A blocked ray leaves curved routes open.
2. For the uniform-radius well and groove, seek to exclude every interior
   maximum of clearance above the lower probe. A trapped component would
   have such a maximum. Bound all possible nearest sites on closed boxes.
   Discard a box only with a proof. Allow up to 14 octree levels and
   100,000 boxes per case. Report any remainder as unresolved. A candidate
   maximum alone cannot establish an escape threshold.
3. Independently query `shared_faces` on the original inputs, one worker.
   Match each retained station to its component, public parent, registered
   mouths and nearest-opening depth profile at both endpoint probes
   (1.4 and 3 Å in the shell, 1.4 and 2.2 Å elsewhere). Identify a split by
   following positions, never by matching integer IDs across queries.
   Check Python and Rust separately. Report mismatches for review.
4. Leave naming open. The test concerns access to **any** boundary point.
   Classifying a valley, a well or a passage also needs local exits,
   wall support and shape. No volume or percentage follows from counting rays.

## Frozen input identities

| Source | SHA-256 |
| --- | --- |
| [Well receipt](index.md) | `3d7f6095c8e0781632df4d61acc0b9d953d3dc3498ca875a7c7c6c9d6515d099` |
| [Groove receipt](../surface_groove/index.md) | `0675a5d05ecb77096eca67375344339e5ca873aa9e86da5c01adcd6fcd70f78c` |
| [Shell quantity records](../shell_with_opening/index.md) | `3a62da60d3812707f254d7a393f61e9f2f241fa103a9a546afa2d12d1d2b4b77` |

The receipts bind the PDB and numerical models. Preserve the difference
of one binary64 step between the shell's reference and reader radii.
