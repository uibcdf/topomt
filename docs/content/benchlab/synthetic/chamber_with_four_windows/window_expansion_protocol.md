# Widen the east arm just beyond its window

In the [bent-arm study](elbow_controls.md), every region with an equal
chamber and arm profile vote was inside the chamber. Widen the passage just
past a window to test whether an equally undecided region can contain
exterior volume. The [long straight arm](neck_controls.md) supplies the
matched control and the original five straight-arm ties supply the frozen
calibration.
{download}`Registered edits and probe radii <window_expansion_input_v1.json>`

## Register two widening treatments

Use the straight long arm's lattice, fixed hull and source atom IDs.
Its spacing is 2.5 Å. The chamber remains the free space in the box
from −2.5 to 2.5 Å along each axis. The east arm crosses the window at
`x = 2.5 Å` and ends at `x = 10 Å`. At the first station beyond the window,
`x = 5 Å`, reduce the radius of the atom at `y = 2.5 Å, z = 0` from
1.25 to 0.625 Å. The second treatment also reduces the radius of its
partner at `y = −2.5 Å`. At the open probe of 0.9375 Å the original
and modified exclusion balls all miss the central box, so the
chamber's accessible set should be identical. In each treated flank,
check that the point 5/16 of a lattice spacing away from the arm axis
was strictly obstructed and now reaches the axis along a free segment.
The all-atom bounds must resolve a positive increase in accessible volume
on the fixed hull.

Check the four original mouth patches and the four window patches at
0.9375 Å. Check that the central box seals at 1.25 and 1.328125 Å and
compare the full-hull inventories and central components to DFND. Record
the measured outcomes even if a construction check or lineage fails.

## Freeze the predictions before scoring

Use the graph-only support and the raw and relative mouth-distance rules
from the [straight controls](neck_controls_protocol.md). Keep the two
policies for equal profile votes. Use the same calibration and probe
schedule, and keep the physical landmarks out of graph selection.
Compare the Python and Rust predictions and record the result before
checking the physical reference. Preserve each withheld inference.

Measure captured, missed and excess volume for each support. For every
initial hop tie record its vote and the volumes inside and outside the
chamber. For the equal profile votes also measure the union added by the
inclusive policy. A strictly positive lower bound outside the central
box demonstrates an inclusion cost. Report an exact zero upper bound
when it is proved, and keep unresolved allocations visible. If there is
no exterior equal vote, report the profiles that actually occurred.
The [owning issue](https://git.uibcdf.org/MolI/topomt/issues/179) retains
the decision about a public chamber rule.
