# Compare capacity cores and depth peaks

Reuse the exact twelve-ball tube. Add the four declared buried
balls for the alternative mesh. Check containment in the four
specified source balls using squared distances. If each smaller
ball is contained at zero probe radius, expanding both by an
equal radius preserves that inclusion. The enlarged input therefore
has the same clearance field and the same free space at every
radius. Verify that the inserted centers lie strictly inside the
original hull.

## Predictions

First replay the five-node chain with capacities 2, 3, 1, 3 and
2 Å, in both node orders. At 0.8 Å the nearest-mouth hop depths are
0, 1, 2, 1 and 0. The bottom-up tree has one birth at the throat.
The radius sweep gives two chamber branches, which join only below
1 Å in the finite interior.

On the atomic tube, compare the increasing clearance from the
middle ring and the decreasing clearance toward the terminal ring
along each half-axis. Their intersection gives each axial maximum.
At fixed x, motion toward the axis increases the distance to the
nearest ball of each original ring. Thus these two axis maxima
bound the clearance in their full halves. Bracket their x coordinates
and clearances with rational arithmetic. Use the listed probe
samples to test absence above the maxima, appearance of two
enclosed branches, terminal access and the interior join. The
earlier chamber anchors need not fit at the first sampled birth.
Keep the actual maximizing positions separate from those anchors.

## Measurements and checks

For each tessellation, run the strict sampled radius tree before
looking up the analytic peak and throat positions. Keep all
component inclusions, opening owners and sampled birth/join
intervals. Check the physical inventory at all six radii with
the independent power-cell validator on the original tube. Apply
the containment proof to the buried variant and match both results
to the same physical reference.

At 2.15 Å compute a bottom-up tree using all physical openings
and integer region hops. Record the actual birth plateaus, maximal
depth and witness locations. For the two analytic chamber peaks
and the middle axial point, report all incident region depths and
which birth plateaus contain them. Measure the volume of the
deepest plateau or the union of tied deepest plateaus. Repeat
the anchor depth check at the sampled enclosed state. Treat
differences of hop depth or region support across the two meshes
as properties of those meshes. The capacity and physical
connectivity checks use their common geometric support.

Use SciPy/Qhull for both meshes and compare Python and Rust
clipping. Run serially on one idle-priority CPU and bound each
stage to 4 GiB address space, 120 CPU seconds and 135 seconds elapsed.
