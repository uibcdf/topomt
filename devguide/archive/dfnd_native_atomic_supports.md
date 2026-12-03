---
summary: Measure and reduce exact edge, face and interior construction on a DFND frame.
issue: https://git.uibcdf.org/MolI/topomt/issues/165
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_support_filters.py::test_atomic_faces_and_edges_recover_all_exact_owner_vertices
normative:
blocked_by: []
supersedes: []
---

# Exact atomic supports on a protein frame

In the [previous study](../archive/dfnd_spatial_cut_intersections.md), the
strict 2LYZ query spent 6.27 s constructing exact atomic supports on a single
worker. Time the edge, face and interior requests separately, then identify
the expensive operations within each. Evaluate a change against the original
library on the same coordinates, radii and probe.

Acceptance requires identical geometry per owner, canonical witnesses, point
location and complete public and dry graphs. Include tangency, coincident atom
centres and nonvertex obstacles. Record whole-query time on one and two cores,
memory and the two independent synthetic whole-hull controls.

## Where the time went

In a fresh crambin query, constructing the atomic edges, faces and interiors
took 0.18, 1.40 and 0.27 s, respectively. In lysozyme they took 0.54, 4.46
and 1.14 s. DFND requested 3,217 triangular faces in lysozyme. The existing
vertex-ball filter certified 1,258 as covered, leaving 1,959 triangles to
construct. In a direct, separately instrumented replay of those triangles,
candidate search took 0.41 s and clipping the individual owners' polygons
took 3.50 s. The complete native triangle batches took 4.24 s in that run.

## Geometry of the selected algorithm

On an edge $A+t(B-A)$, a power difference is affine in $t$. The two
endpoint values therefore define an upper bound, a lower bound, or a test
that holds or fails on the entire edge. Intersect those bounds with $[0,1]$
using integer cross multiplication. Equal bounds produce a point. Only the
endpoints of the final interval need Cartesian coordinates.

On an atomic triangle, the three corner power differences define each
cutting line in homogeneous barycentric coordinates. Record the supporting
line of each incoming polygon edge. A strict crossing of this edge with a
new cut is the cross product of two lines. Its coordinates depend only on
those two original constraints. Orient its weights to have a positive sum,
use integer signs to classify it against later cuts, and convert surviving
vertices to primitive Cartesian coordinates once. When a polygon collapses
to a segment, the cyclic traversal needs a single crossing of that segment.
Exact contact with an existing vertex keeps that vertex. Coincident edge
endpoints, collinear triangle inputs, spatial tetrahedra and constructed
overlap polygons use the established Cartesian clipping path.
[Rust implementation](../../devtools/benchlab/rust_clipping/src/planar.rs)

## Alternatives and direct measurements

Median seconds on one core. Each method constructed every requested support
that passed the existing coverage filter. The first alternative delayed
common-divisor reduction during Cartesian clipping, with a 1,024-bit
threshold on the denominator. A second used barycentric triangles but
evaluated Cartesian planes at the corners again. The selected method uses
the corner powers already computed for owner selection and clips an edge
as a one-dimensional interval. Baseline and selected medians have three
repetitions per input. The two intermediate crambin variants have two.

| Method | 1CRN edges (169) | 1CRN triangles (621) | 2LYZ edges (469) | 2LYZ triangles (1,959) |
| --- | ---: | ---: | ---: | ---: |
| Previous Cartesian | 0.179 | 1.337 | 0.533 | 4.287 |
| Deferred Cartesian normalization | 0.092 | 1.018 | 0.272 | 3.081 |
| Barycentric triangles with recomputed corner values | 0.082 | 0.670 | 0.275 | 2.223 |
| Stored corner powers and exact intervals | 0.063 | 0.568 | 0.208 | 1.912 |

The direct spatial controls took 0.260 → 0.269 s on 48 crambin cells and
1.095 → 1.127 s on 203 lysozyme cells. All four approaches recovered the
previous raw native arrays and their vertex numbering, exact per-owner
vertices, component assignments and canonical witnesses on all three
support types. The lysozyme faces alone contain 66,033 vertex occurrences
across owner cells. Peak process RSS across the direct lysozyme comparisons
was 599–600 MiB, including input and result inspection.

Holding cell planning fixed, the complete first / repeated single-worker
query on 2LYZ took 13.16 / 12.33 s before and 10.43 / 9.71 s after this
change. Crambin took 4.43 / 3.60 s before and 3.44 / 2.65 s after.
Each pair comes from two fresh interpreters with a repeated call in each.
The [external-atom search study](dfnd_native_lower_power_search.md) measures
the subsequent planning change and both changes together.

## Checks and replay

The Rust differential tests compare the ordered vertices and edges against
ordinary Cartesian clipping after successive cuts on oblique triangles and
intervals. They include 960 prefixes of generated plane sequences, all
prefixes of explicit tangent and dimension-changing cuts, a $2^{83}$
translation and a bound smaller than a lattice unit by $2^{-129}$. A
separate Python test clips against every atomic halfspace with rational
arithmetic and checks every recovered owner vertex, including external and
coincident sites. The native query also replays the 183-profile local
archive, independent split-gate and twin-pore certificates and both tube
inputs at all six probe settings.

Build the [development library](../DFND/corrections/validation.md#measured-rust-clipping-pilot)
and run each command within the available resources. The first reconstructs
all exact geometry and checks the ordered planning queries. The second times
the complete public call. Both compare against pinned results.
[Machine-readable measurements](../DFND/corrections/atomic_supports_2026_12_03.json)

```bash
python -m devtools.benchlab.atomic_supports 2lyz --rust-library "$dfn_clip" --repeats 3 --check
python -m devtools.benchlab.frame_preparation 2lyz --rust-library "$dfn_clip" --workers 2 --repeats 2 --check
```
