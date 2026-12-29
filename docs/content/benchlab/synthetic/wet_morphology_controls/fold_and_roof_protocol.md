# Can a blocked line or a hidden exit establish confinement?

Use the two remaining [parent observations](parent_shape_observations.md)
and the [frozen transfers](folded_and_covered_transfer.md). Geometry
inspection suggests the following predictions. Fix them before reading
the new DFND results. Use the exact original coordinates throughout.
In each model the atomic radius is the received 1.88 Å. Contact excludes
the probe center.

## A course on the main carrier of a folded opening

Start with the six vertices of the longest retained course at the
1/32 inset of the 1.1 Å corner. Recover its supporting plane by undoing
the contraction about the recorded hull centroid. Use orthogonal exits
to this plane. Verify that the saved course is a single straight segment.

1. Partition the segment at changes of nearest atom. On each piece
   compare the distance to the nearest atom at the start of a normal
   exit with the minimum over the whole exit. Establish the comparison
   continuously, including the switches where limiting atoms tie.
2. Use the two interior switches and the closest approach to the middle
   atom between them as anchors, alongside all saved vertices. Check
   whether every probe that fits can escape along the local normal.
3. At 1.10 Å predict one continuous clear span. At 1.58 Å expect two
   separated free intervals. Check the straight segment between their
   peaks and a bypass halfway towards the carrier. The bypass should
   stay strictly inside the hull and place both intervals in the same
   open component. Expect one interval at 1.59 Å and none at 1.60 Å.
   These counts concern only the specified line.

The earlier transverse width remains unresolved. A route or an
opening count cannot supply that missing dimension.

## A displaced station beneath a partial roof

Use the covered course at 1.4 Å shifted upward by 1/32 of the probe
radius. Keep the saved station and its entire detour, including its
original endpoint. Remove the twelve roof atoms for the matched control.
Keep exactly the same station. It is slightly higher than the
[earlier reference station](../partly_covered_groove/index.md).

1. Check the vertical exit and detour against every atom. Compare
   route capacity with local fit. An equality proves optimality
   because every escape must include the start.
2. Test a stronger prediction at 1.4 Å. Every straight exit from
   the covered station should be blocked. Prove coverage of five
   hull faces and the left roof, then bound the height of every
   remaining straight segment where it crosses the last complete
   roof column. A single vertical ray cannot establish this claim.
3. Predict escape by detour at 1.40 Å with the roof and by a
   vertical path without it. At 1.44 Å expect loss of fit under
   the roof and free vertical travel in the control. At 1.52 Å
   expect loss of fit in both. Retain the one-station scope.

## Comparison

Use the reference validator's finite domains and exact point and
segment geometry before running DFND. Verify source and support
identity, the original parent and mouth at the saved radius, limiting
atoms and intervals. Compare independent fresh cuts using SciPy/Qhull,
strict shared faces, positive-area dry adjacency, minimum size zero
and one worker. Require agreement between the Python and Rust results
on wet and dry graphs, public families and the selected positions.
Check for mutation after public reads. Stop on a scientific discrepancy.
Review all four controls together before changing a reader or assigning
a local name under [#178](https://git.uibcdf.org/MolI/topomt/issues/178).
