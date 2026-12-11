# Registered area comparison for chamber boundaries

Use the radius-scan stations of the [serial-neck study](../chamber_with_serial_necks/protocol.md).
At the 0.9375 Å probe, bound the total accessible area in the same square on each plane.
Start with an axis-aligned rectangle and bisect both coordinates up to nine times.
An expanded sphere gives a disk in the plane. Use exact integer distances to
classify each tile as free, covered by one disk or unresolved. Sum the free
tiles for the lower bound and include unresolved tiles in the upper bound.
Apply the rule only if every sampled square has one strict free piece. The
separate connectivity check uses an exact clipped power diagram in the plane.

## Rule and controls

Take the ordered radius minima whose brackets lie strictly below those of both
immediately neighboring stations. Starting at the nearest such minimum,
compare its area to that at the next radius minimum. Skip the first if its
area is certainly more than twice that of the next. Retain it if its area is
certainly at most twice that of the next. Return an unresolved boundary if
the bounds straddle the comparison threshold. Repeat at the next minimum
after a skip. A final unpaired minimum defines the boundary by clearance alone.

The factor of two is a control-calibrated margin. It separates the enlarged
near section of the moved-neck arm from the ordinary repeated sections in
the long straight arm. Check all four arms of those two controls, the
serial-neck chamber and the chamber with two offset windows. Retain the
first radius minimum as the baseline. This rule uses a sequence of measured
sections with supplied arm directions. An adjacent distal narrowing can
still make a valid chamber window look enlarged. A sampled radius minimum
can also occur between construction planes.

## Reserved transfer

Keep the east arm of the serial-neck case. Enlarge the first west
section using three unequal atomic radii, and offset the next west
window toward positive y. The reference box extends to that second
west plane at 5 Å. The east, north and south reference windows remain
2.5 Å from the center. Apply the area rule before reading the reference.
Check the path through the displaced west aperture, the complete hull,
the box and its four distinct boundary patches independently of DFND.
Compare the native component at the reference anchors and score the
location errors on all four arms. The area inside the scanned square
and the volume of the chamber are different observables. Assigning a
public chamber requires additional reference cases and a support rule.
