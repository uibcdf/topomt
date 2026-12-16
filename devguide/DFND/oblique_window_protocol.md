# Can an oblique section reach a broad side window?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180)**
Freeze the [new control](../evidence/dfnd_oblique_window_v1/input.json)
and predictions before running the [targeted search](section_openings.md).
Keep the default method and catalogue unchanged.

## Independent geometry

Use lattice units $a=2.5$ Å. Remove the central west to east row and
three sites across each of the two northern rows. Expect one wet parent
with three physical openings at all three probe radii. Expanded radii in
steps are $\rho=7/8,15/16,31/32$. Each occupied voxel is wholly blocked.
Every line between neighboring vacancies is free. Verify the whole
piecewise linear route, including the diagonal from $(0,0,0)$ to
$(4/5,3/5,0)$ and its return to $(1,0,0)$.

On that diagonal use $n=(4,3,0)$ even at its endpoints. Let
$\lambda=x+3y/4$. The distance along the diagonal from its start
is $s=2\lambda$ Å. At the north face $y=2$, the cut fixes
$x=\lambda-3/2$. The window extends in x from $-1-d$ to $1+d$,
excluding both limits, where

$$d=(1-\sqrt{2\rho^2-1})/2.$$

At $x=-1-t$ in the leftmost vacancy voxel, maximizing over
$u=|z|$ the smaller of $(1-t)^2+u^2$ and $t^2+(1-u)^2$
gives $u=t$. The right edge is symmetric. The central span
$|x|\le1$ is open at $z=0$. Thus expect north access precisely
for $\lambda>1/2-d$. A witness follows the plane towards increasing y
with $z=\max(0,-1-x)$. The intact southern row stays at least one step
away. No terminal plane can be reached in this range.

A slab of half-width 0.50 Å increases the available level by $1/4$.
The probe can follow the diagonal to the new level before turning
north. Expect the access interval to grow by exactly 0.50 Å, with
strict tangency blocked. At $\lambda=3/8,7/16,15/32$ respectively,
the horizontal transverse ray just touches an atom while a path at
nonzero z exists. At $x=\pm23/8$ on the axial legs, normal along x,
expect the nearer terminal in the slab and no exit in the plane.

## Measurements

- Check each plane and slab against the independent spatial and planar
  partitions. Match actual crossing IDs. Compare the existing carrier,
  patch, straight and one-turn tests without training on these results.
  Preserve every unresolved search and check the explicit witnesses.
- From the 12 diagonal stations measure first exits on the existing
  equal-area grids of heights 16 and 32. Reuse the minimum distance
  from each atom to the finite ray segment across radii. Check each
  decision against the original strict ray test. Record the open
  fraction and angular moments at fixed points. Test whether a free
  direction implies exit inside the transverse support.
- In a separate positive-area dry query, group shore polygons by dry
  component. Orient normals from dry to wet, weight by polygon area
  and keep the blocked hull separate. Verify closure of the full
  structural boundary. Examine whether the dry partition or its
  orientation summaries change when the window narrows. Check what
  information is gained by measuring blocked directions at the wet
  station as well. Neither observation establishes a convex feature.
