---
summary: Use an exact spatial bound to find lower-power atoms during strict DFND cell planning.
issue: https://git.uibcdf.org/MolI/topomt/issues/166
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_shared_faces.py::test_lower_power_sites_preserve_exact_ties_and_near_ties
normative:
blocked_by: []
supersedes: []
---

# Searching for lower-power atoms in the native frame

The previous Python query scans sites in their original order at each
tetrahedron's equal-power point. A candidate with strictly lower power can
invalidate the radial argument. Consuming that generator took 0.079 s on
411 crambin requests and 0.794 s on 1,299 lysozyme requests. A downstream
face-plane test can accept or reject the candidate and may stop the search.

## Integer bound and exact test

Write the query point as $q=N/D$, with $D>0$. Let $P$ be the comparison
atom's power there and $W$ the largest squared expanded radius among the
eligible sites. If site $i$ has lower power, then
$\lVert N-Dc_i\rVert^2 < D^2(P+W)$. The right-hand side is an integer.
A nonpositive right-hand side admits no lower site. Otherwise its integer
square root supplies a closed search box. For each coordinate use the ceiling
of the lower endpoint and the floor of the upper endpoint in lattice units.
Inspect the shortest of the three sorted coordinate ranges of the same
immutable atom frame, and test the other two bounds. Finally compare
$2N\cdot c_i-D(\lVert c_i\rVert^2-R_i^2)$ strictly against the comparison
atom's value. Larger values of that expression correspond to lower power.
Return hits in the recorded site order. The geometric halfspace tests on
these candidates still run during cell planning.
[Native search](../../devtools/benchlab/rust_clipping/src/atlas.rs)

All ordered result lists agreed with an independent scan of squared
distances over every eligible site. In crambin the 411 lists contained 67
entries in total. In lysozyme the 1,299 lists contained 324. Fully reading
all lists took 0.085 → 0.018 s and 0.864 → 0.068 s, respectively (medians
of three). Tests cover equal powers, the neighbouring rationals around a tie,
negative coordinates, large translations, unequal weights and stable order
with coincident-site representatives.

Holding the new planar clipping fixed isolates the search in the whole
single-worker query. Across two fresh processes per version, lysozyme's
first and repeated medians changed from 9.96 to 9.42 s and from 9.41 to
8.99 s. The effect was smaller for crambin. Its first median rose from
3.35 to 3.38 s, and its repeated median fell from 2.64 to 2.59 s.

## Both native optimizations on the public query

Each measurement starts with the archived PDB and ends with the public
`Topography`. Each cell of the table gives the median of three matched
fresh processes or three repeated calls. The repeated call rebuilds the
same molecular frame in each process. The baseline is the code after #164.
Both versions use the same worker count and CPU affinity within a pair.
The peak-memory column is the highest process RSS seen in that pair.

| Protein | Workers | First query, previous → combined | Repeated query, previous → combined | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 1CRN | 1 | 4.60 → 3.55 s | 3.74 → 2.67 s | 399 → 400 MiB |
| 2LYZ | 1 | 13.68 → 9.83 s | 13.12 → 9.41 s | 638 → 639 MiB |
| 1CRN | 2 | 3.88 → 3.24 s | 2.94 → 2.33 s | 411 → 411 MiB |
| 2LYZ | 2 | 11.17 → 8.46 s | 10.45 → 7.86 s | 675 → 676 MiB |

The [companion clipping study](dfnd_native_atomic_supports.md) isolates
the effect of the edge and triangle algorithms. The [full record](../DFND/corrections/atomic_supports_2026_12_03.json)
contains individual timings, memory, input identities, exact geometry
checks, the independent synthetic checks and runs with only the search
changed. These protein comparisons establish equivalence to pinned public,
wet and dry results. Each protein supplies one conformation. Throughput
over changing molecular coordinates and integration with OpenMM require
their own measurements. Rust is selected explicitly in the development
context.

An instrumented final single-worker query on lysozyme took 10.00 s in total.
It spent 3.42 s receiving the frame and preparing its geometry. Strict graph
assembly took 4.44 s, including 3.56 s constructing atomic supports and
0.29 s determining the cell rules. The nested intervals give the remaining
costs on this frame. In the molecular replay all 5,781 dry tetrahedra and
11,165 dry adjacencies were preserved. The two-pore physical reference
again recovered two regions and four openings, and the six-atom split-gate
reference recovered two regions and two openings.

The selected public DFND, lineage, reporting and documentation run passed
141 tests. The native-context graph and geometry run passed 59, and all
13 Rust tests passed. The two Python selections overlap. Ruff, the local
mypy checks, rustfmt, Clippy, report indexes and the Sphinx HTML build with
warnings treated as errors passed. The committed source reproduced the
measured native binary. Release wheels and the full project matrix have
separate qualification.
