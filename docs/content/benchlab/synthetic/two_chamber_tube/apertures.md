# How wide is the passage here?

Halfway around the [120° bend](../curved_tube_120/index.md), a plane
across the tube contains **17.17 Å²** of free space for the center
of a 1.4 Å probe. Only **9.28 Å²** is connected to the point on
the [widest route](opening_points.md). A wall separates the rest.
Counting both openings together would overstate the available area
by **85%** at this station.

[See the cut and compare the profiles](inspect_apertures.ipynb).
The dashed circle shows how far the center can move in **every**
direction in the plane. It is centered at the route point. Allowing
the disk to move would ask a different question.

## Start with a passage we can solve on paper

Use the two [four-ring tubes](axial_path.md), each with its original
16 atoms and with [four buried sites](buried_split.md) added. A plane
perpendicular to the axis cuts the hull in a square. The excluded
disks project onto the four corners. At each corner only the largest
disk matters. Subtracting four circular sectors and accounting for
overlap gives the independent area in the notebook.

With a **2.15 Å** probe the smallest sampled area occurs at the second
ring, 5 Å from the left end. Sampling every 2.5, 1.25 or 0.625 Å picks
the same ring. The two meshes agree in both controls. The centroid
stays on the axis and the two widths match by symmetry.

| At the second ring | Measurement | What it means |
| --- | ---: | --- |
| Connected area | 0.003210 Å² | Space the probe center can explore within the plane |
| Equal-area radius | 0.03196 Å | Radius of a circle of the same area |
| Centered radius | 0.02830 Å | Distance from the route to the first obstacle in the plane |
| Two principal widths | 0.06544 Å each | Diameters of a uniform ellipse with the same spatial covariance |

On increasing the radius to the lower end of each recorded closure
interval, a tiny opening remains. Its area is $1.87\times10^{-13}$ Å²
for the nearly simultaneous closures and $1.14\times10^{-10}$ Å² for
the control where the throat closes first. At each upper bound the
whole plane is covered. These are mathematical controls with specified
atomic coordinates and radii. The tiny areas test numerical resolution.

## Does the narrowest section move when we turn the plane?

Return to the bend. Mark 15 equally spaced interior points along the
26.94 Å route, numbered 1 through 15. Estimate the tangent from two
points on either side and cut perpendicular to their joining line.
Use the endpoints if the requested span would extend beyond the path.

| Distance on each side | Smallest sampled area | Distance from start | Smallest centered radius | Distance from start |
| --- | ---: | ---: | ---: | ---: |
| 1/16 of the path | 9.07739 Å² | 6.73 Å (4) | 1.53349 Å | 13.47 Å (8) |
| 1/8 of the path | 9.09338 Å² | 10.10 Å (6) | 1.53301 Å | 13.47 Å (8) |

Keeping only the seven even stations preserves each result. Changing
the tangent scale reverses the order of two close contenders. At
station 4 the area rises from 9.07739 to 9.09924 Å². At station 6
it falls from 9.10139 to 9.09338 Å². **The sampled area minimum is
sensitive to how we estimate direction.** Neither profile proves
where the continuous minimum lies.

The midpoint gives the smallest centered radius in both profiles.
At the shorter span its equivalent radius is 1.71906 Å and its
principal widths are 3.15222 and 3.77838 Å. These are descriptors of
the space left for the center **after** choosing a probe. The
[2.93295 Å limit](opening_points.md) concerns the radius of a sphere
that can traverse the entire three-dimensional passage.

## Keep the other openings visible

All 30 planes meet the recorded route exactly once. **26 planes**
also contain free patches disconnected from the route in that plane.
This alone says nothing about connections elsewhere in three dimensions.
The centroid of the selected patch lies in it in every cut. Of the
30 additional patches, 21 have centroids inside excluded disks. A
centroid needs its own clearance check before it can guide a route.

The notebook independently checks the straight areas, the bend
stations and the centered radii. At the midpoint a separate grid
starting on the route estimates 9.2039 to 9.3663 Å² for the selected
patch. This numerical check covers one plane.

The [straight-arm comparison](../chamber_with_staggered_arm_closures/section_roles.md)
now shifts the stations themselves. Even a uniform passage can appear
to have its tightest points at the ends.

## Repeat the checks

Place these five downloads together. The [protocol](aperture_protocol.md)
sets out the measurements and controls. This is a BenchLab experiment
on saved routes. It leaves the topographic features unchanged.

- {download}`Notebook <inspect_apertures.ipynb>`
- {download}`Four-ring cuts <apertures_straight_v1.json.gz>`
- {download}`Bend cuts <apertures_bend_v1.json.gz>`
- {download}`Bend route <interior_bound_v1.json.gz>`
- {download}`Bend coordinates <../../../../../topomt/data/synthetic/curved_tube_120.pdb>`

```{toctree}
:hidden:

aperture_protocol
inspect_apertures
```
