# Test whether section minima survive a change in sampling

Keep the six arms, supplied paths, 0.9375 Å probe and 2.5 Å square
from the [contraction study](window_transition.md). This follow-up
tests localization on known geometries. Preserve the original
station evidence, sleeve volumes, checked partitions and Channel.

## Change only the sample positions

Search the first straight leg, with one probe diameter trimmed from
each end. Include both search endpoints. Space interior samples by
`1/16 nm`, starting at offsets of zero, one half and one third of
a step from the left endpoint. Find isolated high samples and
overlapping high pairs with both outer neighbors strictly lower in
area. Use their positions or pair midpoints as dividers. Search the
entire closed interval between successive dividers, including the
first and last intervals against the endpoints.

Find the global minimum within each such interval. A divider can
hide smaller scale variations within a single interval. The study
does not claim to enumerate all continuous local extrema.

## Require evidence for every exclusion

Use the existing depth-nine square subdivision. Bound free area over
each axial slab by expanding every disk to its maximum radius on the
slab and shrinking every disk to its minimum radius. Bisect up to six
times. Discard a slab only when a feasible section has strictly lower
area in bounds or a strict geometric comparison rules the slab out.
Keep all remaining possibilities, including disconnected ties.

A sufficient geometric comparison applies if all expanded atoms that
can reach the slab's square prism have centers in one plane interior
to the search interval. Check for an exposed point of a positive
radius disk inside the square at that plane. Try the four cardinal
points of each disk and require strict clearance from every other
disk there. All contributing disks shrink away from the plane and
the exposed arc frees positive area. Only the plane can minimize
area among those sections and the plane itself. Require a single
proven interior position before reporting localization. Preserve
intervals when the proof fails.

## Check against fixed and analytic controls

Save the locations before comparing to the archived station decisions.
Require the same ordered positions and section bounds for all three
offsets. Reuse a volume decision only at an exact match to the
same source and position. Retain both repeated-window ties, the
censored competitor and the reopening abstention. A missing or
unresolved location prevents replay of that arm.

Also test two spheres of radius `1/64 nm` with probe `1/64 nm`
in the same square. Place them at `(0, -1/16, 0)` and
`(1/32, 1/16, 0)` in nm. On `[0, 1/32]` the two section disks
are disjoint and wholly inside the square. Their total excluded
area is maximal at `1/64 nm`. Require the retained interval to
contain this interior point and to exclude both atom planes.
Keep both minima when two equal spheres instead lie on the axis
at `±1/16 nm` in a single search interval `[-1/8, 1/8]`. A flat
profile must retain its full interval.
