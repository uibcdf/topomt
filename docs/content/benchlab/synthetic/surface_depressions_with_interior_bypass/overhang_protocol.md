# Resolve a passage that closes again as height increases

Add one sphere over the northern pass of the frozen raised-wall
control. Preserve the center hull, probe and all original atoms.
The new expanded sphere meets both sides of the northern passage.
Use the existing two depressions and the declared middle plane
to study connectivity at a fixed height and in three dimensions.

## Predictions

At a fixed height every route between the two depressions crosses
the line $x=0$ in the cut. The active obstacles on that line are
the three middle-column floor spheres and the new overhang. The
northern aperture opens first. The overhang starts as an isolated
point inside it and divides it into two gaps. Near the bottom of
the overhang its circle touches the two floor circles in close
succession, removing both gaps. The southern aperture opens
later. The northern aperture then reopens above the upper contact
between the overhang and the northern floor circle.

Enumerate every circle extremum, pair intersection and contact
with a footprint edge that falls in the vertical window. Enclose
these heights with outward rational intervals. The order and
intersection of the blocked intervals on the middle line can
change only at these events. Check in every intervening band how
many free intervals remain. Keep the very short band between the
two early sphere contacts. Do not infer its existence from a
fixed-height sample grid.

At five registered heights check connectivity independently in
thin three-dimensional slabs with the power-cell validator. The
two fixed lateral witnesses shall be separate, connected,
separate, connected and connected. At the height of the closed
section, also check the volume below that height. The interior
connection through an earlier aperture shall survive in this
larger volume, and in the full hull.

## Native comparison

Use the exact strict sectional geometry. At each band witness,
attach every free interval to both lateral depressions using a
fully checked polyline. When the whole line is blocked the two
lateral points shall be in distinct sectional pieces. Keep
ordered traces through native DFND for the open routes. Compare
the section results with the separately checked thin volumes.
Avoid deducing an all-path closure from the obstruction of just
one proposed route. The event guarantee concerns the declared
separator and the specified height interval.

Run both clipping backends on the same SciPy/Qhull mesh. Run stages
serially on one idle-priority CPU, one numerical thread, 4 GiB
address space, 120 CPU seconds and 135 seconds elapsed per stage.
