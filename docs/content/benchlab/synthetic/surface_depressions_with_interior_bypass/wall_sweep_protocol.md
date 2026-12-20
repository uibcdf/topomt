# Recover the first connection along a wall

Compare the original floor with one modification. Move the outer row
at positive $y$ from one unit to $5/4$ units, including the two roof
sites at its corners. Keep the atom radii, probe and source IDs. The
declared chart is the upper envelope of the expanded floor balls
over the full horizontal footprint of the center hull. The roof
stays above this region.

## Expectations from the geometry

In the symmetric input the two basin minima at $(\pm1,0)$ first
communicate along the wall at $\sqrt{21}/4$ units. There are two
tied passes, one on each side of the middle row. In the modified
input the dominant minima move to $(\pm1,9/40)$. At those positions
the nearest ball in the moved row ties the two nearest middle-row
balls. The wall height there is $\sqrt{(5/4)^2-(41/40)^2}$ units.
For each input, test whether the two lowest distinct basin births
recover these landmarks without receiving the landmarks as seeds.

Any path between the basins crosses $x=0$. The widest gap in the
on-plane row changes from two gaps of one unit to one gap of
$5/4$ and one gap of one unit. The first pass moves to $(0,5/8)$
with height $\sqrt{75}/8$. The southern pass stays at
$(0,-1/2)$ and $\sqrt{21}/4$. In each case follow a vertical line
in the footprint from each basin to the pass latitude, then a
straight horizontal line between the two longitudes. These paths
attain the barrier from the middle plane without exceeding it.

Use strict clearance when testing caps. The middle section below
the three registered caps has 0, 0 and 2 free patches on the
symmetric input and 0, 1 and 2 on the modified input. The tests
straddle each predicted threshold. The original 3D wet regions can
communicate above these caps. Recheck cap-restricted connectivity
at the independently defined lifted basin witnesses on both
inputs with the power-cell validator. Additional shallow regions
on a capped domain may coexist with the two selected basins.

## Experiment without basin seeds

Read the coplanar wall atoms from the positive-area wall inventory
of the finite strict DFN. Give the detector the chart, probe and
number of target basins only. Construct the exact projected power
diagram. Track the connected components of the lower wall as
height rises, grouping simultaneous events. Retain the two
lowest births if they are unambiguous. At their first join report
all tied crossings lying on paths between the two previous basins.
Do not give the detector the test caps, dividing plane, pass
coordinates or source atom identities of the expected passes.

After prediction, verify the basin and pass positions and their
limiting heights against the independent geometry. Locate lifted
witnesses for these predictions in the same full native DFN as
the wall inventory. Confirm positive wall area from the predicted
bounding atoms. Compare the section counts and cap connectivity.
Repeat with both DFND clipping backends on SciPy/Qhull. Preserve
the exact critical heights squared and the tied support.

Use one numerical thread per serial stage, one idle-priority CPU,
4 GiB address space and 120 CPU seconds with 135 seconds elapsed
per stage. Keep the graph experiment specific to a designated
single-valued coplanar wall.
