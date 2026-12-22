# Independent route-window transfer on a rectangular lattice

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Frozen window policy](route_window_policy_protocol.md)

The [input](../../docs/content/benchlab/synthetic/simple_cubic_lattice/rectangular_window_transfer_v1.json)
extends one axis of the full cubic lattice. It places spheres at the 27
Cartesian products of the coordinates `{-5/8, 0, 5/8}` on x and
`{-1/2, 0, 1/2}` on y and z, in nm. Its original hull is the full
rectangular box since all eight corners are present. Atom and probe radii
are `5/32` and `1/8 nm`; the expanded radius is `9/32 nm`. The terminal
planes are `x=±5/8 nm`. Every point of the route `y=z=1/4 nm` has distance
at least `sqrt(1/8) nm` from all centers and fits. The station is at `x=0`.

At one probe diameter the slab is `|x| ≤ 1/8 nm`. On each of its four
clipped lateral hull faces, choose the atom at `x=0` with the corresponding
fixed face coordinate and the closest grid position in the remaining
axis. This atom is at squared distance at most
`(1/8)^2 + (1/4)^2 = 80/1024 nm²`, smaller than the squared expanded radius
`81/1024 nm²`. No part of either terminal plane is in this slab. Complete
coverage of the physical side faces therefore blocks access to the original
hull in the one-diameter window, even for paths that can turn.

The fixed 0.30 nm and the two-diameter windows both admit the path through
`(9/64, 1/4, 1/4) nm` to `(9/64, 1/2, 1/4) nm`. The first leg follows the
through-route. On the second leg, every atom has x-distance at least
`9/64 nm` and z-distance at least `1/4 nm`. The sum of their squares is
`337/4096 nm²`, larger than `324/4096 nm²` for the expanded sphere. Thus
the path exits the original side face with strict clearance on both legs.
These inequalities test the declared scales and the same selected route.
They were derived before running DFND on this variant.
