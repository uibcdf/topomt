# Select the separator of a displaced passage

Start from the frozen overhang control. Move its four middle-column
centers along x by 3/8 of a lattice spacing and lower the overhang
by 1/512 spacing. Keep the radii, probe, hull and height window.
Use two fixed basin witnesses with the same y coordinate. The moved
column separates them, and their midpoint lies away from the column.
The first northern passage closes earlier because the overhang
arrives sooner. The southern circle event keeps its original height.

## Information available to the selector

Give it the two lateral witnesses, the height window and the captured
DFN. Restrict the experiment to vertical planes normal to the x axis.
Propose the midpoint of the witnesses, coordinates of the atoms with
positive wall area and coordinates of patch witnesses on a finite
DFN route. Keep candidates between the proposed lateral witnesses.
Use the exact circle-event schedule at each candidate plane to find
fully blocked bands bounded on each side by open sections. Check
the registered piece continuity and an explicit segment path for
each free interval at representative heights. Compare the widths
of the verified closed bands with outward bounds, keeping ties and
unresolved alternatives. Prefer the longest verified closure.

## Independent reference and controls

Generate the reference from the shifted middle-column geometry,
using its separation and the exact circle equations. Check the
five thin slabs and the larger capped volume independently with
power cells. Score the proposed separator position, the first
opening, the subsequent closure and the southern reopening. The
fixed-height closure must coexist with an interior connection in
the cap. Keep the reference plane and heights out of the selector.

Replay the centered overhang as a positive control. Include the
detached banks as a negative control for the proposed sequence of
wall openings and closures. That geometry has a full-volume
connection, and a separate exact bound already certifies wall
separation. Run both DFND clipping backends on the same SciPy/Qhull
mesh. Use one idle-priority CPU, one numerical thread, 4 GiB address
space, 120 CPU seconds and 135 seconds elapsed per stage.
