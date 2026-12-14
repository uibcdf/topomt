# Center a probe along a curved route

In the [120° bend](../curved_tube_120/index.md), a probe can travel
between two fixed points with any radius below **2.886450186 Å**
(rounded). The tightest point of the refined route is the entrance.
This lets us prove a limit that applies to **every route between
these same points**.

[See the transverse section and the three radius profiles](inspect_centering.ipynb).

## Move the interior points

Start with the [eight-segment path from the two mouth distances](axial_path.md#how-much-better-could-the-path-be).
Its endpoints match those of the supplied curve. The other seven
points come from the DFN. They give us a path through the channel
and a first estimate of its local direction.

Imagine sliding a sphere in a plane across the channel. For each
possible center $x$ in that plane, the nearest atomic surface sets
the available radius

$$
C(x) = \min_i \bigl(\|x-c_i\| - R_i\bigr).
$$

Here $c_i$ and $R_i$ are the center and radius of atom $i$.
The sphere can approach atoms on either side of the plane.
We want to increase $C(x)$ while staying in the opening in the
plane that contains the starting point.

We divide a square in the plane into smaller squares. For any one
atom, the farthest corner gives an upper bound on the available
radius throughout a square. If even that corner leaves too little
room, we can discard the square. We check a clear segment back to
the original point and verify that the probe cannot leave through
the perimeter of the search window. All interior sections in this
study give a radius bound within **0.001 Å**. Several positions
could still give the same radius.

We first checked the [square rings](axial_path.md#a-straight-tube-gives-us-an-exact-answer)
at a probe radius of 2.15 Å. All 28 sections kept the known axis.
Starting 0.01 Å off-center in the throat, the search returned to
within 0.00055 Å of that axis on both meshes of both controls.

## Check the space between the sections

In the bend we keep the 1.4 Å probe and use either seven interior
points or fifteen after inserting midpoints. A span of one estimates
the direction from the nearest point on either side. A span of two
looks one point farther when available. The starting segment lengths
range from 2.565 to 3.857 Å, or half those values with midpoints.

| Route | Segments | Span | Length (Å) | Limiting radius (Å) | Limiting atom |
| --- | ---: | ---: | ---: | ---: | ---: |
| Initial, matched ends | 8 | — | 24.9426 | 1.83188 | 56 |
| Refined | 8 | 1 | 25.2343 | 2.80820 | 56 |
| Refined | 8 | 2 | 25.2378 | 2.81684 | 56 |
| **Refined** | **16** | **1** | **25.4390** | **2.88645** | **2** |
| Refined | 16 | 2 | 25.4351 | 2.88592 | 79 |
| Supplied curve | 10 | — | 25.2380 | 2.75288 | 56 |

The two 16-segment routes differ by just 0.00053 Å in limiting
radius. In one, the entrance sets the limit. In the other, atom 79
limits the route **between** two sections. This difference is
resolved for these exact polylines. It is smaller than our tolerance
when searching for section centers. We cannot rank the two ways of
estimating direction in general from this result.

We tested every full segment against all atoms. We also filled the
strip between the old and new routes with triangles and checked their
interiors and edges. This verifies a continuous deformation within
the free passage at 1.4 Å. Following the selected route in both
directions on the original DFN reproduced the same crossings in
reverse order.

## Why the entrance proves a limit

Every candidate with the same starting point $p$ must fit there.
Atom 2 gives the bound $\|p-c_2\|-R_2$. In this particular model
all 144 atoms have the same radius. An independent check of the
16 segments shows that no point along the selected route comes
closer to any atom than $p$ does to atom 2. The path therefore
realizes the best possible minimum clearance for those endpoints.
At equality the sphere touches an atom, which excludes passage
under the strict convention.

This argument also explains a useful negative result. With the
**original points automatically chosen on the mouths**, the exit
limits the probe to 1.76424 Å before and after centering. The next
question is how to choose the two points on the mouths themselves.
A different choice can change the answer. The experiment establishes
neither a unique centerline nor a limit across all entrance choices.
The [automatic opening study](opening_points.md) lets both endpoints
move and checks the limit imposed by the interior of the tube.

## Inspect the evidence

Place these three downloads together. The notebook independently
checks all 2,304 atom–segment distances. Its figure uses NumPy and
Matplotlib. The [predictions](centering_protocol.md) preceded the
four trials. The independent entrance proof followed selection.

- {download}`Notebook <inspect_centering.ipynb>`
- {download}`Section bounds, paths and endpoint proof <centering_v1.json.gz>`
- {download}`Original coordinates <../../../../../topomt/data/synthetic/curved_tube_120.pdb>`

```{toctree}
:hidden:

centering_protocol
inspect_centering
opening_points
```
