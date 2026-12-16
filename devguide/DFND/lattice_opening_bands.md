# A narrow strip on the regular lattice

**15 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [earlier comparison](mesh_sections.md#lattice-controls) stopped
during the integration of a free opening. We reproduced the rejection
using two planar triangles from the received 61-site regular lattice.
Both now pass, including the strictly positive tip in each cut. On both
grids all 49 aperture profiles agree with the frozen SciPy record for
every choice of the planar Delaunay diagonals tested below.

## Reproducing the precision loss

Use `pathological_perfect_cube` at 0.4 Å with the original
[received binary64 coordinates](lattice_exposure.md). In the unshifted
grid the plane $x=-9/20$ nm separates bands $-2$ and $-1$. The two
triangles are related by exchanging $y$ and $z$. Each has one connected
free patch on the `shared` opening, ID 10 in this SciPy run. IDs below are
zero-based source indices. The power cell selecting the disk can belong
to a site outside the triangle.

| Plane | Triangle | Controlling atom | Affected bands |
| --- | --- | ---: | --- |
| maximum $z$ | 19, 38, 47 | 9 | −2, −1 |
| maximum $y$ | 23, 42, 51 | 21 | −2, −1 |

The left vertex of the affected power-cell triangle lies about
$3.4232\times10^{-17}$ nm to the left of the exact cut. On one edge of
the clipped tip the endpoints are only $2.7146\times10^{-33}$ nm apart.
The whole tip has positive clearance. Its exact area in nm² is

$$
\frac{217690290979609252562729925893727649}
{4685170992422520751070625033491931409600646683774013233684240939947754576736052838400}.
$$

These scales reflect exact arithmetic on the received input. They
carry no implication about the physical accuracy of the coordinates.

The [previous edge formula](https://git.uibcdf.org/MolI/topomt/src/commit/ffce93fc0cb9bda5e06e15b8c2982ef85d16876f/devtools/benchlab/crossing_area.py)
bounded a disk integral even when the entire triangle was clear.
Differences of two angles on a very short edge can have large interval
width because each argument divides by a small projected determinant.
The old result at 128 bits contained the true area. Its width exceeded
the absolute limit $10^{-12}$ nm². The rejection was correct.

| Calculation on the smaller tip | Lower bound positive | Width (nm², approximate) |
| --- | --- | ---: |
| Original, 128 bits | No | $6.4315\times10^{-8}$ |
| Original, 256 bits | No | $1.8900\times10^{-46}$ |
| Original, 512 bits | Yes | $1.6323\times10^{-123}$ |
| Direct triangle with scaled square root | Yes | $1.2567\times10^{-88}$ |

For either tip the original 128-bit bounds before clipping were

```text
lower = -5471289298482308712485507824987 / 170141183460469231731687303715884105728
upper = 10942578596964617424971015649973 / 340282366920938463463374607431768211456
```

## Decision and independent check

The [developer integrator](../../devtools/benchlab/crossing_area.py)
still returns zero for a degenerate triangle or three covered vertices.
For a potential disk intersection with no vertex strictly inside, it
checks the exact minimum distance from the atom center to the closed
triangle. The orthogonal projection or a nearest point on an edge
attains this minimum. A disk entirely inside a triangle can cover
positive area even when every vertex is free.

When the minimum squared distance is at least $(R_i+p)^2$, the
overlap has zero area, including a tangency. Return the norm of the
cross product of the triangle edges divided by two. Extra fractional
bits compensate for a small squared norm. The endpoints remain dyadic
for accumulation. A positive overlap retains the original disk
integral. The [strip calculation](../../devtools/benchlab/opening_bands.py)
keeps the original budget. On a failed band it now reports the axis,
shift, index, total interval, widest contributing fragment and its
geometry. The opening loop adds its ID and model digest.

As a separate check on the two named tips, one vertex lies left of
the cut $d$, and the three abscissae satisfy $x<d<y\le z$. The left
tip has area $A(d-x)^2/((y-x)(z-x))$, with $A$ the uncut triangle
area. This follows by scaling its two edges from that vertex. The
[regression](../../tests/test_lattice_opening_bands.py) uses the exact
planar determinant and the $x$ gap alone to prove separation. The
[smaller controls](../../tests/test_opening_bands.py) include a tilted
triangle, reversed order and an interior disk.

## How much does this cover?

Enumerate noncollinear triples on each of the seven hull planes.
Test the circumcircle against all sites on that plane using integer
coordinates. With $u,v$ the edges from the first vertex, write
$x=u\cdot u$, $y=u\cdot v$, $z=v\cdot v$ and $D=xz-y^2$.
Then $t=z(x-y)u+x(z-y)v$ is twice the circumcenter offset times $D$.
A site at offset $w$ lies inside the circle if
$D(w\cdot w)-t\cdot w<0$. Group each empty circle by all its boundary
sites. Verify the projected area and the site inventory on each plane.

Four cells are triangles. The remaining 57 are cyclic quadrilaterals.
Try both diagonals on each quadrilateral, for a total of 232 triangle
supports. Match each free patch to its physical opening by locating
its exact witness in the original SciPy DFN. Check the two grids
against each triangle's uncut area. On each tile both diagonal choices
must have the same owner and overlapping bounds in each band.

The sum of the intersections of the local intervals lies inside every
possible sum. Check that common interval against the
[frozen profile](mesh_sections.md#archive-and-checks) per opening and
band. Independently sum the **maximum widths** per tile to bound the
width of every choice. This proves the area check without enumerating
a product of choices. Some planar choices might not occur together on
any single volume mesh.

The old provider run did not retain its failed triangle. The two
reproductions establish a sufficient numerical cause. They cannot
identify the exact order of the old failure. We did not rerun TetraRex
or certify its volume mesh or contact brackets here. No change to DFND,
the reference validator or the catalogue follows from this correction.

## Replay and scope

Run in `MolI_dev@3.14` on one CPU with single-threaded numerical libraries.

```bash
python -m pytest -q tests/test_opening_bands.py tests/test_lattice_opening_bands.py tests/test_crossing_area.py
```

For the precision table, use the original `_triangle` and `_outside`
at TopoMT `ffce93f`, setting their module constant `BITS` to 128, 256 or
512 in an isolated process. Use the triangles returned by `_pieces` in
the lattice test for the two named sites. Clip at the exact cut and
select the smaller tip on the left before summing.

The focused selection passed 66 tests covering apertures, wall areas,
mesh sections, local exits, opening shapes, lattice exposure and reporting.
A separate SciPy replay with `shared_faces` and `positive_area` matched
the archived bands at both groove radii and on both lattices at 0.4 Å.
On Ixtlilton the tests took 116 seconds and the replay took 45 seconds.
Both stayed below 350 MiB peak RSS on one idle-priority CPU. Full CI,
installation and platform checks stay with the
[qualification checkpoint](../forgejo_receiving_2026_11_20.md).
