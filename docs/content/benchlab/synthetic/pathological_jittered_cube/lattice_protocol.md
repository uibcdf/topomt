# What changes when the lattice moves?

## Predictions before integration

Compare the original [regular](../pathological_perfect_cube/index.md)
and [displaced](index.md) lattices at probe radii 0.4 and 1.4 Å.
Use the checked models, positions and hulls of their original reference
receipts. Keep the current public families and child counts fixed.
The question concerns the physical basis for interpreting those labels.

- At 0.4 Å match the 48 windows by their sampled side and lattice
  square. Identify the remaining opening by its shared positive exits.
  Check all reference points against the openings of each parent.
  Keep each opening's patches and optional `Mouth`. Expect the shared
  opening alone to exceed the summed area of the 48 windows in both
  lattices. At 1.4 Å test the same exposed sides with the windows closed.
- Expect positive atom-facing area in both small-probe cases, including
  the parent with zero nonpermeable carrier faces. Compare surface area
  per atom, total wall, free hull, volume, volume-weighted principal
  spreads and centroid accessibility as in the [three controls](../surface_groove/shape_protocol.md).
  Record hop depth separately. Leave the ordering of the wall areas open.
- Seek a continuous set of exposed positions in both fixtures. Intersect
  the actual hull with $x,y,z\geq-4$ Å. Check that every expanded sphere
  lies strictly below at least one of these three coordinate cuts. If
  so, every interior point in the intersection admits every direction
  of the positive octant all the way out. Verify an interior point
  and its positive exits. Report the exact intersection volume and its
  share of the free volume. A failed bound leaves this test undecided.

## Measuring an opening

The regular hull has six axis-aligned faces and a seventh face cutting
off the empty corner. Split both surfaces into the same seven sectors.
From $(-1,-1,-1)$ Å, classify a point with displacement $(u,v,w)$ by
the largest of $-u,-v,-w,u,v,w,u+v+w$. This identifies the first face
on the **nominal** truncated cube along the ray. Keep actual area on
the measured hull, including sloped facets. Check that the origin is
strictly inside both hulls, so sector ties have zero surface area.
One opening can contribute to several sectors.

Sum the true areas within each opening. Require agreement across sectors,
uncut patches and the free hull integrated through three-dimensional
power cells. Check the regular windows independently using the area of
a rectangle minus the union of the four corner disks. Use outward
bounds of width at most $10^{-12}$ nm² for areas. Preserve the exact
input coordinates and the original shape precision targets.

The fixed cuts and reference axes describe these two constructions.
A difference in aperture, wall area, unimpeded directions or hop
depth alone cannot establish a sustained passage. Compare with the
tube and groove before discussing any catalogue decision.
