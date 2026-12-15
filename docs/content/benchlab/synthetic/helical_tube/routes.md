# Follow the coil or take a shortcut?

A 1.4 Å probe can cross the [helical tube](index.md) in less than
32 Å. The most spacious path we found follows the coil for almost
84 Å. **Both connect the same two points in one channel.** At 2.2 Å
only the winding path of this pair still works.

```{figure} helix.png
:alt: A green line winds around the coil while an orange line cuts across the interior between the same two ends.
:width: 720px

The widest route (green) and an interior shortcut (orange) in
MolSysViewer. The 384 transparent spheres are the atoms. Both lines
have the same drawing radius of 0.35 Å. See the [notebook](inspect_routes.ipynb)
for the actual space available along each path.
```

## Which path should we draw?

Pick the point with the most room on each mouth. Keep these points
fixed and check every straight segment against every atom. The limiting
radius is the smallest distance from the path to an atom's surface.
A sphere just touching the surface is blocked. The numbers below are
rounded.

| Route with automatic endpoints | Length (Å) | Limiting radius (Å) | 1.4 Å | 2.2 Å |
| --- | ---: | ---: | --- | --- |
| Widest passage | 83.7941 | 2.365489 | Clear | Clear |
| Shorter winding passage | 83.0192 | 2.205503 | Clear | Clear |
| Shortcut touching the hull near the exit | 31.7485 | 1.420777 | Clear | Blocked |
| Same shortcut moved slightly inward | 31.7383 | 1.417014 | Clear | Blocked |

The green path has the **largest possible minimum radius** for this
pair of mouth supports. The bottleneck lies 26.13 Å along it, where
three atoms (indices 111, 114 and 134, starting at zero) limit the
probe simultaneously. Other paths could be equally wide. The orange
path shows how short a crossing can be. Its length is an upper bound
on the shortest feasible distance.

## What did the first search miss?

The method that worked on the [bend](../two_chamber_tube/opening_points.md)
joined centers of empty spheres inside the hull. It found the green
path. At 1.4 Å even its shorter proposal took 80.74 Å. We already
knew a short crossing existed, so we checked the boundary.

Imagine dividing the hull into cells according to which atom is
nearest. Where a cell meets the hull, the intersection creates new
edges and corners. Including them in the search revealed the shortcut.
Its penultimate point is on the hull. Moving that point 1/1024 of
the way toward the mean of all atom centers gives the orange path.
Moving it 1/128 of the way blocks a 1.4 Å probe. The difference
matters when smoothing a line for display.

We also repeated the search using the original reference endpoints.
At 1.4 Å the new path takes 31.75 Å and admits radii below about
1.421 Å. The earlier 35.02 Å path allows about 1.492 Å. This
comparison holds the ends fixed independently of the automatic choice.

## Why can we rule out a wider crossing?

Within one nearest-atom cell a single sphere determines what is
blocked. Every connected piece of free space reaches a free corner,
and the clear edges capture which corners can reach one another.
Neighboring cells share their common face. Joining the corners and
edges across all cells lets us test for a crossing anywhere inside
the hull.

We allowed each end to start anywhere on the full triangles supporting
its mouth. At the exact limiting radius the two sides disconnect.
The minimum clearance of the green path matches that limit exactly.
This check uses the common atomic radius of 1.88 Å and the recorded
coordinates. It establishes capacity for these supports.

At 2.2 Å the reference and DFND both find the channel, a separate
pocket and a void. The pocket has its own mouth. We followed the
channel's two mouths in both directions. The two curves at 1.4 Å
give different ways through the same channel. Counting how often
their projections wind around the axis can be misleading near that
axis. It does not count channels.

## Repeat the checks

Place the first four downloads together. The notebook rechecks the
hull, segment clearances and inward moves, then compares the result
with the saved upper bound. Rebuilding the complete cell graph is
a separate BenchLab calculation. The [first protocol](corridor_protocol.md)
and [follow-up](clipped_protocol.md) describe the two searches.

- {download}`Notebook <inspect_routes.ipynb>`
- {download}`Original coordinates <../../../../../topomt/data/synthetic/helical_tube.pdb>`
- {download}`Reference hull and probes <reference_v1.json>`
- {download}`Clipped cell records and routes <clipped_v1.json.gz>`
- {download}`First search at 1.4 Å <corridor_1_4_v1.json.gz>`
- {download}`First search at 2.2 Å <corridor_2_2_v1.json.gz>`
- {download}`DFN passage records <passages_v1.json.gz>`

```{toctree}
:hidden:

corridor_protocol
clipped_protocol
inspect_routes
```
