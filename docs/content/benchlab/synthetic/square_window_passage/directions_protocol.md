# Two measurements on the sphere of directions

A surface can face the observer and still be hidden by a nearer wall.
Compare orientation with the first boundary seen from a fixed point.

## Directional areas

For a unit vector $u$ and a boundary $S$ measure

$$
P_S(u)=\int_S |n(x)\cdot u|\,dA.
$$

Use the [same two surfaces](wall_fraction_protocol.md) as for the total
areas. Keep $P_W$, $P_H$ and $P_W/(P_W+P_H)$ for the three coordinate
axes. Also check the diagonal $(1,1,1)$ on the paired prisms. Count
overlapping projections with their multiplicity. Reversing $u$ leaves
the answer unchanged. Translating a surface patch leaves its normal
unchanged. The two four-layer prisms should therefore agree in every
direction despite their different midpoint exits.

## First visible exit

From a strictly free position, mark a direction open only if the entire
straight segment to the first hull crossing has positive clearance. Test
the six signed axes separately. For a map of the sphere take equally
spaced midpoints in azimuth from $-\pi$ to $\pi$ and in the cosine of
the polar angle from 1 to $-1$. Use 128 by 64 cells and compare with
64 by 32. Round each direction component after scaling by $2^{32}$.
The test is exact along each resulting rational direction. The fraction
of open samples estimates a solid angle divided by $4\pi$. Very narrow
windows can fall between samples on both grids.

## Where to look

- On each four-layer prism at 0.40 Å, use the common axial midpoint
  and the free-volume centroid. Compare the entire maps at each point.
- On the well, groove and narrow tube at 1.4 Å, test the
  [centroid](../surface_groove/opening_shape.md) only if its complete
  numerical enclosure clears every expanded sphere. Use the midpoint
  of its coordinate bounds as the reproducible station.
- Compare the well and groove along seven parallel upward rays at
  $y=0$, 0.5 Å below each roof, at $x=-4.5,-3,-1.5,0,1.5,3,4.5$ Å.
  Use the same heights relative to the roof for both. Keep a blocked
  starting point distinct from a blocked direction.
- For the tube use the seven [fixed path positions](../local_exits_and_walls.md).
  For a separate control use the [shell origin](../blind_well_d6_r6/escape.md)
  at 1.4 and 3 Å. Only a separate connectivity check can establish
  closure or a route that turns.

These are tests of physical geometry. They assign no new feature types.
