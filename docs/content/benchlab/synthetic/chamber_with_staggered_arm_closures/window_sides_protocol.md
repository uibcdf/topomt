# Does the space on either side reveal a chamber window?

The [three identical outlines](window_shape.md) in the long arm leave
the window ambiguous. Test whether the largest relative loss of room
on the way out identifies the transition. Earlier studies used the
[spans between neighboring necks](../chamber_with_nearby_tight_neck/index.md).
Here both sides have equal length fixed by the probe. The coordinates,
probe and candidate planes are supplied. This study tests how to rank
those planes inside an arm.

## Measurement fixed before scoring

Use the open probe of radius $r=3/32$ nm. Orient each arm away from
the supplied center. At each plane require one connected free patch
inside the square of half-width 1/8 nm centered on the original axis.
Use one strictly free point of this patch as a witness on the common
face of two rectangular boxes. Extrude the square toward the center
and toward the exterior by **one probe diameter** $L=2r$. Require
both boxes inside the hull, with the inner box ending at or before the
center when traveling inward. Never truncate a box.

In each box use the independent volume checker to bound the connected
volume containing the witness to absolute width $10^{-9}$ nm³. Retain
the total free volume too. Report connectivity inside the box, since
a path leaving it could reconnect these regions in the full hull.
For inner and outer connected volumes $I$ and $O$ take

$$
D(L)=\frac{I-O}{I+O}.
$$

Thus $D>0$ means more space on the chamber side. Use the monotonicity
in each argument to bound the contrast. Keep every candidate whose
upper bound reaches the greatest lower bound. Choose a section only
if its lower bound is positive and strictly exceeds all other upper
bounds. Abstain on overlap, a nonpositive or uncertain maximum, or any
missing candidate measurement. Report each reason. Give no advantage
to the first station or to a small aperture.

Repeat at $L=r$ and $L=3r/2$ for sensitivity. Keep the diameter as
the primary length whatever these results show. Report agreements,
reversals and losses of resolution separately. Also report which
observations have the same unique choice at all three lengths.

## Controls and transfer

* Repeat all 21 arm observations from the [shape protocol](window_shape_protocol.md)
  with their original candidate lists and labels. Include both arms
  on each of the five meshes. Retain all alternatives from the
  [partition check](fixed_sections.md#how-much-does-the-reference-tell-us).
* Check the east arm of the [shifted layer](../chamber_with_shifted_neck_plane/index.md),
  [taper](../chamber_with_tapered_arm/index.md) and
  [short arm](../chamber_with_short_arm/index.md). Take the internal
  atomic layers as candidates, including the shifted 2.734375 Å layer.
  In these three known constructions the first layer is the window.
  Expect incomplete coverage near the short arm's mouth.
* For a separate transfer combine the extended chamber and tight
  distal throat from the previous experiment with the single enlarged
  wall atom, now at the new window. Increase only the radius at
  $(1/2,-1/4,0)$ nm to $17/128$ nm. Keep the east window at 5 Å and
  test planes at 2.5, 5 and 7.5 Å. Check the chamber box and hull
  independently and compare the full native result with those hull
  connections. Keep this combination out of the controls.
* Use a uniform tube as a negative control. Place atoms of radius
  1/8 nm at all sites $(i,j,k)/4$ nm for $i=0,\ldots,4$ and
  $j,k=-1,0,1$, omitting the axial line $j=k=0$. Test the same three
  internal planes. Reflection about each plane preserves the local
  obstacles within reach of either box. Require zero in every contrast
  interval and no selected window.

The previous geometries and construction labels are known. Freeze
the predictions before checking the labels and reserved topology.
Require the declared window in each fully covered arm, no selection
in the uniform tube and unchanged decisions on the repeated meshes
for the rule to transfer across these controls. A different valid
cut can still preserve connectivity. Retain negative results and
withhold automatic chamber assignment.
