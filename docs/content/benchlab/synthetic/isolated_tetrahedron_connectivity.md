# Can the probe go around a blocked edge?

In tetrahedron B of the six-carbon system, follow edge 3–5 from left to right.
Its midpoint is $2\sqrt{2}$ Å from each of atoms 1 and 2. A carbon excludes
the probe center out to $1.70+p$ Å. At $p=1.0$ Å the middle of the edge is
open. At $p=1.4$ Å atoms 1 and 2 block its middle, leaving two free intervals,
one on each side. The four faces each admit the larger probe. Can it move
between the two intervals while staying in the tetrahedron? [Six-carbon system](separated_gates/index.md)

```{figure} figures/tetrahedron_edge_sections.png
:alt: Central cross sections. The two expanded atoms leave a gap in B at 1.0 angstrom, cover its full section at 1.4 angstroms, and leave a gap in the detour tetrahedron at 1.4 angstroms despite blocking the edge midpoint.
:width: 100%

Each triangle is the section at $x=0$. Its vertices are the two atoms $P,Q$
and the midpoint $M$ of the opposite edge. The shaded disks are the parts
excluded by $P,Q$. The green area has strict clearance. The other two
atoms lie 8 Å from this plane. All three panels use carbon radii.
```

## Two tetrahedra with the same edge counts

Use the vertex order $P,Q,U,V$ and the following coordinates in Å.
The first row takes atoms 1, 2, 3 and 5 from the BenchLab PDB.

| Geometry | $P$ | $Q$ | $U$ | $V$ |
| --- | --- | --- | --- | --- |
| B | $(0,-2,0)$ | $(0,2,0)$ | $(-8,0,2)$ | $(8,0,2)$ |
| Detour | $(0,0,0)$ | $(0,0,6)$ | $(-8,3,0)$ | $(8,3,0)$ |

For **both** geometries at 1.4 Å, the strictly free interval counts are
$0,1,1,1,1,2$ on $PQ,PU,PV,QU,QV,UV$, respectively. Each face touches a
free interval, so it also admits strictly clear positions in its relative
interior. Yet B has **two** free regions and Detour has **one**.

* In B, any path between the two sides must cross the triangle $PQM$.
  The expanded balls of $P,Q$ cover it completely. The open interval on
  each side supplies a witness. These facts prove separation. The independent
  three-dimensional reference counts exactly two components.
* In Detour, $M$ is blocked, but the point $(0,1.4,2.9)$ in the same section
  is free. From $(-4,3,0)$ on the left interval, go through $(-3,1.4,2.9)$
  and $(3,1.4,2.9)$ to $(4,3,0)$ on the right interval. Exact minimum-distance
  checks pass along all three segments. A direct segment between the endpoints
  collides.

Both results also hold when $P,Q,U,V$ take individual radii of
**1.70, 1.55, 1.52 and 1.80 Å** (C, N, O and S). A separate four-atom
control at $(7,0,0),(0,7,0),(0,0,7),(3,3,3)$ has one region at 1.0 Å
and six at 1.4 Å under each assignment. Six is an observed count.
All these comparisons use strictly positive clearance and exact rational
coordinates and radii.

## What can a pair of atoms decide?

For an isolated pair at distance $d$, the segment between the atoms
contains a free interval exactly when $d>r_i+r_j+2p$. Other atoms can
cover parts of that interval. To recover all free intervals on a molecular
edge, intersect the segment with every relevant ball of radius $r_k+p$
and remove the union of their closed intervals. Tangency blocks the
point of contact. A strictly free point on an edge has a small free ball
around it. In each incident tetrahedron that ball also reaches the adjacent
faces. This explains how an edge interval can link face patches. Travel
along the entire edge is a separate question.

A pair can also supply a **positive proof of separation**. Choose a planar
section spanning the tetrahedron, with a strictly free point on each side.
On that section, split the polygon along the line of equal spherical power
of the pair. On each resulting polygon, test whether the ball of smaller
power covers every vertex. A ball is convex, so coverage of the vertices
certifies coverage of the entire polygon. This test works with unequal
radii. If the two balls cover the section, every path between the witnesses
meets an obstacle. Other pairs, other sections, and additional obstacles
can also cause separation. One covered cut alone gives a lower bound on
the region count.

(local-power-connectivity)=
## Counting regions for a fixed probe

Let $T$ be the convex hull of four noncoplanar atomic centers $v_i$.
For each atom define $\pi_i(x)=\lVert x-v_i\rVert^2-(r_i+p)^2$ and
$g(x)=\min_i\pi_i(x)$ over all relevant atoms. The center is free exactly
where $g(x)>0$. The weights depend on the probe radius. This is the
fixed-probe power diagram. [Aurenhammer, 1987](https://doi.org/10.1137/0216006)

1. Solve three linear equations for the point $q$ of equal power $W$
   to the four vertex atoms. If $W\leq0$, the tetrahedron is empty. More
   generally it is empty if its squared distance from $q$ is at least $W$.
   A single separating face plane can certify this bound.
2. In an isolated tetrahedron with $q\in T$ and $W>0$, every free point
   can reach $q$ along a straight segment. There is exactly one free
   component. If $q$ lies outside $T$, slide each free point toward $q$
   up to the first visible face. Count the connected free patches on the
   union of those faces, joining patches wherever they share a free edge
   interval. This yields the exact number inside $T$.
3. With additional atoms, step 2 applies if every relevant atom has power
   at $q$ at least $W$. An expanded ball strictly beyond a supporting
   plane of $T$ can be discarded first. Otherwise BenchLab uses the full
   three-dimensional clipped-power-cell construction and its checker.

**Why the segment works.** Write $x=\sum_i\lambda_i v_i$ in barycentric
coordinates of the four vertices. Expanding squares gives

$$
g(x)\ \leq\ \sum_{i=1}^4\lambda_i\pi_i(x)
       = W-\lVert x-q\rVert^2 .
$$

Under step 2 or its all-atom condition in step 3, $g(q)=W$. For
$y=(1-t)q+tx$, $0\leq t\leq1$, the quadratic interpolation identity gives

$$
g(y)\ \geq\ (1-t)W+tg(x)-t(1-t)\lVert x-q\rVert^2
      \ \geq\ g(x)+(1-t)^2\lVert x-q\rVert^2 .
$$

When $q$ is outside, a face $H\leq0$ is visible if $H(q)>0$. The first
point of the ray segment from $q$ to $x$ in $T$ has parameter
$\max_{H(q)>0}H(q)/(H(q)-H(x))$. This parameter is continuous on $T$
and equals one on the visible faces. Sliding to that point therefore
preserves all components and fixes points already on the visible faces.
On each face the calculation clips its triangle into power polygons.
Within each such polygon just one closed disk needs to be excluded.
Its free vertices and wholly free polygon edges recover its connected
pieces. Matching them on their shared boundaries joins the pieces. These
polygon edges include edges inside an original triangular face.

## Check against the systems

The six- and 16-carbon PDBs provide an all-atom cross-check against
the independent 3D construction for each nondegenerate native tetrahedron.

| System | Probe | Empty | One region | Two regions |
| --- | ---: | ---: | ---: | ---: |
| Six carbons | 1.0 Å | 0 | 4 | 0 |
| Six carbons | 1.4 Å | 0 | 2 | 2 |
| 16 carbons | 1.0 Å | 0 | 28 | 0 |
| 16 carbons | 1.4 Å | 0 | 14 | 14 |

The 16-carbon mesh also contains three exactly flat rows, excluded from
these three-dimensional counts. [Parallel passages](parallel_passages/index.md)

The narrow, dense tube contains 81 argons (radius 1.88 Å) and 445
nondegenerate native tetrahedra. As a sensitivity control, keep the same
coordinates and tetrahedra and cycle the MolSysMT van der Waals radii of
C, N, O and S by atom index. Each run uses the actual nm coordinates and
probe received by DFND and interprets those binary values exactly.

| Tube at 1.4 Å | Empty | One region | Split | Empty by bound | One by center | Visible faces | Full 3D |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Original Ar | 402 | 43 | 0 | 225 | 11 | 209 | 0 |
| Same geometry, cyclic radii | 388 | 57 | 0 | 206 | 0 | 131 | 108 |

The first three counts describe the tetrahedra. The last four count how
the algorithm decided them. The finite tube at this probe has a verified
bent path even though five segments of the native centerline collide. The
local census rules out fragmented tetrahedra as the explanation for those
collisions in the original tube. The prevalence in molecular structures
and the cost in production DFND remain open. [Tube comparison](tube_reference_comparison.md)

The experiment counts local regions in BenchLab. To use them in the DFND
graph, each local region needs its incidence with the free patches of each
face. Neighboring cells can then be joined through the same physical patch.

```bash
python -m pytest -q tests/test_benchlab_tetrahedron_connectivity.py
python -m devtools.benchlab.tetrahedron_census --probe 1.4
python -m devtools.benchlab.tetrahedron_census --probe 1.4 --mixed
```


(native-shared-face-results)=
## Native shared-face results

The public `shared_faces` query reproduces all 183 checked local profiles in the
corrections catalog, including each face-patch witness and its parent region.
For complete systems the independent validator constructs its own power
diagram over the hull of the input atom centers. It locates the native region
witnesses and the patches on the hull, checks that they are strictly free,
and compares both partitions and their incidence.

| Input | Probe (Å) | Finite regions | Hull openings |
| --- | ---: | ---: | ---: |
| Regular tetrahedron | 1.2 / 1.4 / 1.7 | 1 / 1 / 0 | 4 / 0 / 0 |
| Six-carbon separated gates | 1.0 / 1.4 | 1 / 2 | 1 / 2 |
| 16-carbon parallel passages | 1.0 / 1.4 | 1 / 2 | 5 / 2 |
| Narrow straight tube, original Ar | 1.4 | 1 | 2 |
| Same tube, cyclic C/N/O/S radii | 1.4 | 1 | 2 |
| Twin hexagonal pores | 1.4 | 2 | 4 (two per lumen) |

In the mixed tube 388 of 445 solid tetrahedra are empty and 57 have one free
region each. The independent whole-hull check assigned all 57 region witnesses
and both hull-face witnesses to the expected component and openings. The
native query used the power bound for 206 tetrahedra, visible faces for 131
and complete 3D clipping for 108. It evaluated 624 of 913 distinct faces and
87 edges. In a matched one-core run the full public query took 14.51 s with
adaptive construction and 22.74 s with 3D clipping in every cell. The local
region-to-patch, global component and opening partitions agreed. On the same model, three fresh public queries per policy gave median times
of 0.80 s for local capacity and 14.55 s for strict shared faces. This fixed
model measures query cost.

A developer pilot moves exact clipping into Rust. On the same mixed tube the
matched serial Python run took 14.87 s. Three complete queries with Rust
clipping on one core gave a median of 4.67 s. A persistent pair of workers
processed a single frame in 3.06 s. The complete finite network and public
feature identities agreed. The ordinary installation uses the Python kernel.
Protein trajectory throughput requires a separate benchmark.
{ref}`Public query and records <shared-face-dfn>`.
