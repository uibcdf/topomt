# Where can a sphere travel?

A sphere of radius **1.4 Å** can travel around the
[120° bend](../curved_tube_120/index.md). It hits the wall if it heads
straight for the other end. Can we recover the turn using just the
network, the atomic coordinates and the radii?

[Inspect the two curves and their radius profiles](inspect_axial_path.ipynb).

## A straight tube gives us an exact answer

First use the [four-ring controls](throat_volumes.md). Both mouths
have a square arrangement of source atoms. Take the mean position
of the distinct atoms supporting each opening. Check that each point
belongs to its intended opening. Now join the two points.

For these controls, that simple construction recovers a **15 Å** axis.
The tightest point lies **5 Å** from the left end. Here is how we know.
For a ring centered at $x_i$, put $a=3.75$ Å. The squared distance to
the nearest of its four atoms is

$$
(x-x_i)^2 + (a-|y|)^2 + (a-|z|)^2.
$$

Inside the square, every ring gives its greatest distance at $y=z=0$.
The atoms on any one ring share a radius. Subtracting that radius and
taking the minimum across rings preserves the maximum at the center.
The extra buried atoms in the second mesh lie inside the original
balls. They leave the profile unchanged.

Every route between the two ends must cross the plane of the second
ring. Its four atoms, numbered 4 through 7 from zero, set a limiting
radius of $3.75\sqrt{2}-3.125 \approx 2.178300859$ Å. **Equality
would mean contact.** The probe has to be smaller to pass.

| Four-ring control | Starting radius (Å) | Last tested passage (Å) | First tested closure (Å) |
| --- | ---: | ---: | ---: |
| Narrow interval | 2.15 | 2.178300643 | 2.178301156 |
| Throat first | 2.15 | 2.178295517 | 2.178303719 |

Each row was checked on both meshes. At the two smaller radii the
throat meets four regions on the 16-site mesh and lies inside one
region on the 20-site mesh. The axis, length and limiting atoms agree.
At the largest radius in each row the independent partition places the
two ends in separate regions. Both ends still accommodate the probe.

## Recover a turn from the two mouths

The same straight construction fails on the bend. In this exploratory
follow-up, each end of the trial path is a checked free point on an
opening. In the channel, count the minimum number of crossings from
each node to each mouth. These two counts place the node along the
passage. Group nodes at similar positions, then average their free
points to propose intermediate stops. A mean can be blocked. We check
each complete segment against all 144 atoms.

| Segments | Minimum available radius (Å) | Passage at 1.4 Å |
| ---: | ---: | --- |
| 1 | −0.7325 | Blocked |
| 2 | 0.5068 | Blocked |
| 4 | 1.4841 | Clear |
| 8 | 1.7642 | Clear |

A negative value puts the center inside an atom. Of these four trials
the eight-segment path has the most room at its tightest point. This
minimum falls at the chosen exit. Following the path backwards visits
the same regions and face patches in reverse order. At a probe radius
of 3 Å the two surviving openings are in separate pockets. There is no
pair to join within one component.

## How much better could the path be?

After selection, replace just the two endpoints with those of the
supplied curve. Keep all seven interior points. The table now compares
two routes between **identical points**.

| Route | Length (Å) | Length / chord | Limiting radius (Å) | Distance along route to minimum (Å) |
| --- | ---: | ---: | ---: | ---: |
| Graph proposal with matched ends | 24.9426 | 1.2054 | 1.8319 | 8.2244 |
| Supplied ten segments | 25.2380 | 1.2197 | 2.7529 | 8.1779 |

Both minima come from **atom 56**. The slightly longer route gives
the sphere about **0.92 Å more room**. This is a reason to refine the
interior points before calling a path a centerline. Neither route
establishes the largest possible radius in the bend.

The [centering experiment](centering.md) moves the interior points
and checks whether the entrance itself can become the limiting point.

## Reproduce the comparison

Place these three files in one directory and run the notebook. The
last cell uses NumPy and Matplotlib for the figure.

- {download}`Notebook <inspect_axial_path.ipynb>`
- {download}`Measurements and ordered crossings <axial_path_v1.json.gz>`
- {download}`Bent tube coordinates <../../../../../topomt/data/synthetic/curved_tube_120.pdb>`

The [first predictions](axial_path_protocol.md) cover the straight
case and the supplied bend. We designed the distance experiment after
seeing the blocked chord. It uses the two openings and the 120 wet
nodes of the channel. The separate pocket does not contribute nodes.
The matched endpoints are a subsequent diagnostic. These are BenchLab
measurements on the strict Python DFN. No new feature is registered in
`Topography`.

```{toctree}
:hidden:

axial_path_protocol
inspect_axial_path
centering
```
