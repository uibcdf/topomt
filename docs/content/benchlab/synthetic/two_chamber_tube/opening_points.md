# The widest route through the bend

How large a sphere can travel from one mouth to the other if we let
it choose **both endpoints**? In the [120° bend](../curved_tube_120/index.md)
the limit is **2.93295323 Å** (rounded). At the narrowest point a
sphere of the limiting size touches three atoms at once. Passage
requires a radius strictly below the exact limit.

```{figure} widest.png
:alt: A green line follows the hollow interior around the bend through translucent argon spheres.
:width: 660px

The 44 straight segments of one widest route, drawn in MolSysViewer.
The green line has a constant display radius of 0.35 Å. The
[notebook](inspect_openings.ipynb) shows the actual limiting sphere.
```

## Start at the two openings

We used the strict DFN at 1.4 Å to identify a channel with two
openings. A third opening belongs to a separate pocket. We withheld
the reference curve and its endpoints. At 3 Å there is no component
with two mouths and the procedure returns no route.

As a first check, we tried the [four square rings](index.md) at
2.15 Å. The center of each end lies on the diagonal shared by two
triangles. In both tubes, with and without the four buried sites, we
recover that point once and retain both incident patches. The
straight route has a limit of 2.178300859 Å at the second ring.
A probe that fits at either end can still get stuck inside.

Each mouth of the bend also has two supporting triangles. We found
the point furthest from the atomic surfaces on each triangle and
checked which free patch contains it. This gave four pairs of
endpoints. For every pair we kept the seven interior points from
the graph, then [centered the path in transverse planes](centering.md).

| Route | Segments | Length (Å) | Limiting radius (Å) | Where |
| --- | ---: | ---: | ---: | --- |
| Original graph proposal | 8 | 24.926 | 1.764245 | Exit |
| New endpoints on the widest parts of the mouths | 8 | 24.937 | 1.831881 | Inside |
| Same ends with transverse centering | 16 | 25.392 | 2.886584 | Inside |
| Same ends through empty sphere centers | 44 | 26.938 | 2.932953 | Inside |

The best points on the openings admit radii approaching 3.05067 and
3.06429 Å. Could another choice of endpoints get us closer to those
values? To answer that we need an obstruction inside the tube.

## A barrier that every route crosses

Imagine letting the probe move anywhere inside a tetrahedron and
only checking whether it can cross the next face. This gives it
more freedom than it has in the real tube. Even with this freedom,
it must cross one of **73 triangles** that together separate the
two openings. The most generous triangle has corners at atoms 64,
66 and 79 (zero-based indices). Its three corners alone put the
2.93295323 Å ceiling on the passage.

For a second check, join centers of empty spheres and connect them
to the chosen endpoints. The whole path must stay inside the atomic
center hull. We tested every atom against every point along each
segment by finding the closest approach analytically. The smallest
distance to an atomic surface equals the ceiling exactly. All three
contacts occur inside segment 24, counting from one.

The [independent notebook](inspect_openings.ipynb) checks the
separation and all 6,336 atom–segment pairs. This proves the largest
possible minimum clearance between these two opening supports for
the recorded spherical model. Other paths may be equally wide.
The 16-segment alternative saves 1.55 Å of travel for a loss of
0.04637 Å in limiting radius. Which path to draw depends on the
question. A [fork](../branched_tube_y/index.md) also needs more than
a single line to show all its arms. On the [helix](../helical_tube/routes.md)
even one pair of openings admits very different routes.

How much room is there to move sideways along the widest route?
The [transverse sections](apertures.md) show why a wall matters
even when the route crosses the plane only once.

## Repeat the checks

Place these files together. The two [opening](opening_points_protocol.md)
and [interior](interior_bound_protocol.md) protocols record the order
of the experiments. This is a synthetic development case with
uniform atomic radii. The curve and certificate are BenchLab results.

- {download}`Notebook <inspect_openings.ipynb>`
- {download}`Automatic endpoints and four trials <opening_points_v1.json.gz>`
- {download}`Separating faces and widest path <interior_bound_v1.json.gz>`
- {download}`Original coordinates <../../../../../topomt/data/synthetic/curved_tube_120.pdb>`

```{toctree}
:hidden:

opening_points_protocol
interior_bound_protocol
inspect_openings
apertures
```
