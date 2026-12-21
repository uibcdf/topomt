# Find the orientation of a local separator

Shift the x coordinates of the four displaced column centers by
minus one quarter of their y coordinates. Preserve the original
outer sites, hull, anchors, probe and reference heights. The local
shear produces an oblique column with binary64-exact coordinates.
The outer sites can affect the true passages and must be included
in both the detector and the independent checks.

## Selection and scoring

Give the detector the captured DFN, two basin witnesses and the
height range. Seed proposals with the anchor bisector and with
vertical planes through pairs of positive-area wall atoms. Keep
planes that separate the two anchors. Their in-plane directions
and offsets are taken from the coordinates of the actual wall
atoms. No reference plane or transition height enters selection.

Clip each plane to the box. Enumerate all circle events in the
plane's exact rational coordinates. Seek an entirely blocked band
between two open bands and rank by the duration of the closure.
At every band witness require agreement with strict horizontal
point location. A positive gap must belong to the connected
slice piece of both anchors. Keep near ties and rejected candidates.

The reference orientation is the normal of the sheared column.
Apply the separate circle quadratic in its in-plane metric to the
three limiting pairs and check the five thin slabs and closure cap with the
independent three-dimensional power-cell validator. Compare the
selected plane, event heights and endpoints with this reference.
Use the displaced axial model as the matched positive control and
the detached banks as the negative control. An unresolved wall
separator can coexist with connected anchors in the full DFN.

Run the two clipping backends on the same SciPy/Qhull mesh. Use
one idle-priority CPU, one numerical thread, 4 GiB address space,
120 CPU seconds and 135 seconds elapsed per stage.
