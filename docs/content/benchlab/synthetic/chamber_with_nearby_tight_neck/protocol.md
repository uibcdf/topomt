# Local chamber support near a tight downstream neck

Use the seven east-arm profiles in the [longitudinal study](../chamber_with_taper_and_local_neck/index.md).
Reserve one more geometry with the local neck moved from 5 to 4.21875 Å
from the center. Move the entire atomic layer. Keep the other layers,
the radii, the probe at 0.9375 Å and the nominal chamber window at 2.5 Å.
Independently check the chamber, hull and local contact reference.

Carry the minimum-position intervals from each of the three station
grids into bounds on the corresponding section areas. Use the mean
free area of the preceding span and of the following span. Each mean
divides independently verified free volume by the span length. The
first preceding span begins half a lattice spacing from the supplied
chamber center. Subsequent spans use the refined constriction endpoints.

## Two local comparisons

In the first comparison, admit a candidate when its section area is
at most half the mean of the preceding span. In the second, require
the section area to be at most 90% of the smaller of the two adjoining
means. The factors are set using the earlier moved and mixed controls.
For each rule, start at the nearest candidate. Skip a candidate only
if its lower area bound exceeds the upper bound of the scaled reference.
Keep the first candidate whose upper area bound is at most the lower
scaled reference bound. Withhold a choice if those bounds overlap.

Compare the two rules with the earlier longitudinal rule. Preserve all
selections and their errors in the reserved case even if the shorter
span biases a local comparison. This study tests a center, a straight
east sleeve and one probe radius. The geometric reference must also
show that the axial center line is less restrictive on either side of
the chamber window within its shorter registered neighborhood.
