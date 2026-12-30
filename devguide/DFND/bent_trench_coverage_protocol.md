# How much of the bent trench does each run cover?

This test follows the [unequal-arm control](bent_trench_width_control.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178). Reuse its
1.25 Å capture, opening and frozen shape observations. Measure the
projected spatial reach of the runs before interpreting the whole parent.

## Sections and four kinds of support

The three accepted windows give the same endpoints for each run. Use the
two endpoint coordinates of the cleft-like run along $x$, and the two
of the groove-like run along $y$. Extend those four planes over the hull.
The diagonal of a short span and the direction of a longer secant affect
its width measurement. The planes here quantify extent along the two
specified arm axes. They leave the shape observations themselves intact.

Measure the free volume and upper opening area inside just the $x$ band,
inside just the $y$ band, inside both bands, and outside both bands.
Use their disjoint union as the denominator. The intersection measures
space that either band could claim. The remainder shows how much is
missed by both bands. Retain the signs of the four planes and the
original aperture when checking the public partition.

Compare with two strictly clear rectangular prisms on the independently
supplied strips. Use the original length of each strip and trim the
transverse bounds by one probe-excluded radius plus $h/16$ from
each bank. Take the depth from the top to $z=17h/16$. Check all atoms
against each prism. A prism bounds a clear neighborhood of the measured
strip. A longitudinal band also includes spaces that the strip did
not measure. Report both without assigning the extra space to a shape.

## Independent bounds

Use units of the lattice pitch $h$. The floor contains every site at
$z=0$. Above it, a retained horizontal site is a full column through
$z=4$. For fixed $(x,y)$, let $d_f$ be the horizontal distance to
the nearest lattice site and $d_c$ the distance to the nearest retained
column. With expanded radius $h$, the free part of the vertical line
satisfies $z^2+d_f^2>1$ and $\delta(z)^2+d_c^2>1$, where $\delta$ is
distance to the nearest integer. If $d_c>1$, the columns impose no
restriction. At the roof the floor is clear and the area requires
$d_c^2>1$.

Only the corners of each unit horizontal square can put a column within
distance less than one of its interior. Subdivide the square into
rectangles at dyadic positions and at the exact band planes. Bound
squared distances to each corner on every rectangle. Integrate the free
line lengths with outward integer square roots and sum separate planar
areas. Grid lines have zero measure in the integrals. Use nested grids
and require a width of at most one percentage point for each share.
The grid bounds geometric measures independently of DFND and carries no
claim about graph connectivity.

## Compare and interpret

Check the strict Python capture against the frozen wet and dry signatures
and the original parent and opening. Supply the four archived stations
to the joint partition query. Compare its bounded volume per sector and
the public total volume and opening area with the independent integrals.
Verify where the original opening occurs after cutting. Every cut is a
measurement on the same parent. The test sets no threshold for a
catalogue decision and leaves the shared and unmeasured support visible.
