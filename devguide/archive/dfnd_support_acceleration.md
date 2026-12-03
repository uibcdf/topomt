---
summary: Reduce exact work on edges and faces of the strict DFN while preserving both graph views.
issue: https://git.uibcdf.org/MolI/topomt/issues/160
status: resolved
opened: 2026-12-02
closed: 2026-12-02
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_support_filters.py::test_face_cover_meets_at_three_balls_and_retains_a_small_free_patch
normative:
blocked_by: []
supersedes: []
---

# Which parts of strict DFN construction can we skip?

At the start of this study, constructing local supports accounted for 61% of
the complete 1CRN query and 66% on 2LYZ. Rejecting an entire dry tetrahedron
at the interior-classification stage saved little time because most of those
cells already took a cheap route. This study measures lower-dimensional work
that affects both wet and dry cells and the cost of passing exact geometry
between Rust and Python. [Whole-frame profile](../DFND/corrections/protein_pilot.md#where-a-whole-frame-spends-time)
· [Whole-cell experiment](../pending_proposals/dfnd_dry_tetrahedron_prefilter.md)

## Covering a support before clipping

Let an atom at vertex $v_i$ have expanded radius $R_i$ and power
$f_i(x)=\|x-v_i\|^2-R_i^2$. Touching its ball excludes a probe center.
A ball containing every corner contains their convex hull. This works for
an external atom and for a polygon constructed at a coplanar seam.

An atomic edge of length $d$ is covered by its endpoints' balls whenever
$d\le R_a+R_b$. For a triangle, three covered edges alone still allow a
central hole. For barycentric coordinates $\lambda_i$ of a point $x$, take

$$F(x)=\sum_i\lambda_i f_i(x)
      =\sum_i\lambda_i(\|v_i\|^2-R_i^2)-\|x\|^2.$$

This concave quadratic bounds $\min_i f_i(x)$ from above. On the edge from
$a$ to $b$ at fraction $t$, its value is
$t(1-t)d^2-(1-t)R_a^2-tR_b^2$. When the endpoint balls cover the edge this
is at most $-((1-t)R_a-tR_b)^2$. Once all three edges pass, a positive
maximum of $F$ must therefore be in the triangle's interior. There its
gradient vanishes at the planar equal-power point. Its barycentric location
and power sign use squared integer lengths and the two-by-two Gram
determinant. A collinear triple has its entire convex hull on an edge. A
nonpositive maximum certifies coverage. An inconclusive test requests
the original all-atom partition. The exact isosceles regression has a free
patch at radius $25/8-2^{-75}$ and a blocked face at $25/8$.

A free witness received from a contained edge, face or seam polygon already
satisfies every atom inequality. If its destination has exactly one free
component it belongs there. General point queries still verify strict
clearance, including radial projections. Likewise, when two skeleton
vertices already have a proven path, their common edge cannot change the
component partition. Skipping its distance calculation makes no assertion
about that edge's own clearance.

## Keeping exact constructions together

The development extension clips each owner's power cell and computes the
free skeleton before returning to Python. A planar cut processes its single
polygon directly. Three-dimensional cuts retain their cap polygons,
including tangencies. A shared homogeneous vertex is stored once. All its
owners have the same power at that point. A segment with two free ends is
tested at its nearest point to the owning atom, using integer products and
strict signs. Representatives and point-location ties use lexicographic
Cartesian order even when homogeneous denominators differ. Python receives
the unique vertices, owner incidences and component representatives and
assembles the complete public result. An older clipping-only extension can
still be selected for comparison. [Native kernel](../../devtools/benchlab/rust_clipping/src/support.rs)

## What the checks protect

The fixed inputs cover isolated regions, two passages in one tetrahedron,
multiple patches of a face, heterogeneous radii, outside atoms and
differently triangulated coplanar faces. The independent catalog stores
individual face witnesses and their ownership for 183 local cases. For both
proteins, replay checks the exact input and probe, every graph field including
the witnesses and work counts, and promoted feature identities. The separate
dry fingerprint covers atom quadruplets, mesh neighbors, banks, blocked
face adjacencies, interfaces and motifs. The six original tube profiles
have archived hull-opening memberships. Their replay also checks the full
dry view. Whole-protein and trajectory reference certificates have a wider
scope than this study. [Catalog](../DFND/corrections/pilot.md)
· [Protein replay](../../devtools/benchlab/dry_prefilter.py)
· [Tube replay](../../devtools/benchlab/tube_shared_faces.py)

## Complete single-core queries

The clock spans the original protein PDB input to the returned public
`Topography`. The two tube models are already received when their clock starts.
Both studies use one numerical-library thread and a single pinned logical CPU.
The first three Rust columns below use independent fresh-process medians of
three trials per configuration. Python also has three trials per configuration
on 1CRN. The Python figures for 2LYZ are one matched pair.

| Protein | Previous Rust clip (s) | Python filters, previous Rust clip (s) | Filters and fused Rust (s) | Saved vs previous Rust | Public Python before → after (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1CRN | 7.99 | 7.29 | 5.96 | 25.3% | 19.93 → 17.95 |
| 2LYZ | 27.63 | 24.38 | 19.83 | 28.2% | 70.18 → 62.36 |

All single-core peaks were below 371 MiB on 1CRN and 603 MiB on 2LYZ.
The crambin dry graph retained 1,839 tetrahedra and 3,571 face adjacencies.
Lysozyme retained 5,781 and 11,165, respectively. Their source atoms, dry
interfaces, depths and motifs agree with the archived records.

| Tube and probe (Å) | Previous Rust (s) | Filters and fused Rust (s) | Finite regions | Hull openings |
| --- | ---: | ---: | ---: | ---: |
| Narrow 1.2 | 2.31 | 1.45 | 1 | 2 |
| Narrow 1.4 | 2.17 | 1.31 | 1 | 2 |
| Narrow 2.5 | 1.19 | 0.93 | 0 | 0 |
| Wide 1.4 | 2.17 | 1.31 | 1 | 2 |
| Wide 2.5 | 1.89 | 1.05 | 1 | 2 |
| Wide 5.0 | 0.65 | 0.46 | 0 | 0 |

Tube times are one original panel and two new panels (median for the latter).
The [individual trials, exact input and output fingerprints, counts and peak memory](../DFND/corrections/support_acceleration_2026_12_02.json)
retain the measurements separately. The package uses the improved Python
algorithm. The compiled routes in these tables use the explicit development
extension.

## What still costs time

In separate instrumented runs, the face test alone certified 421 of the
1,042 distinct requested triangles on crambin (40.4%) and 1,258 of 3,217 on
lysozyme (39.1%). The edge test certified 26 of 195 and 56 of 525 requested
edges. These denominators count the supports the adaptive strict algorithm
actually asks for. The triangle tests combined took 0.008 s and 0.027 s.

| Time in a complete single-core query (s) | Crambin | Lysozyme |
| --- | ---: | ---: |
| Public query, instrumented | 5.91 | 19.04 |
| Receiving the atom model and constructing the network substrate | 1.97 | 4.27 |
| Constructing the strict region graph | 3.28 | 12.83 |
| Of which, building atomic edge, triangle and tetrahedron supports | 2.69 | 10.14 |
| Building raw tetrahedron and face records | 0.14 | 0.48 |

The support timer is inside the strict graph timer. The substrate includes
the mesh and the existing probe-independent operators made available to
TopoMT users. Saving the construction of an additional dry cell cannot
remove the cost of receiving the molecule or constructing that substrate.

## Two workers on one frame

The local worker experiment splits tetrahedra between two processes. Each
receives the original atom model. The parent assembles the ordered graph.
We timed one cold and one warm calculation after a matched serial call,
using the same input file, atom selection and probe. Serial and parallel
versions agree on every scientific graph field, all promoted feature
identities and the independent dry fingerprint. Per-process support-cache
counts differ because shared faces can be requested in both workers.

| Protein | Matched serial (s) | Two workers, including startup (s) | Two persistent workers (s) | Repeated support builds |
| --- | ---: | ---: | ---: | ---: |
| 1CRN | 6.09 | 6.32 | 5.05 | 121 of 1,237 distinct supports |
| 2LYZ | 19.99 | 18.31 | 16.86 | 350 of 3,742 distinct supports |

A persistent pool saved 17% on crambin and 16% on lysozyme in this trial.
The serial portions, process communication, repeated supports and memory
for the parent plus both workers all matter. These runs use two distinct
physical CPU cores, one numerical-library thread per process and a 4 GiB
per-process address-space limit. A single frame per protein establishes
feasibility. A live OpenMM throughput estimate needs a trajectory, sampling
cadence, latency distribution and the effect on the simulation.

## Alternatives tested

- **Weighted spatial windows.** Sort atom centers along each Cartesian axis.
  For a power threshold $U$, a candidate has
  $|x_k-c_{ik}|^2\le U+\max_i R_i^2$ on every axis. Search the shortest
  integer interval, then evaluate exact powers and retain boundary ties.
  The prototype tried this at rational equal-power points, at atomic corners
  with a largest-threshold cache, and at both. The combined single trials
  took 18.81 s on 2LYZ and 5.91 s on 1CRN versus 19.68 s and 5.77 s in
  their first fused controls. On the tubes either ordering occurred.
  The current implementation retains its bounded, sorted corner rows.
- **Tetrahedron bounding box.** A second prototype used the smallest
  Cartesian slab around the tetrahedron expanded by the largest atomic
  radius to reject distant candidate intruders. On 2LYZ a matched replay
  took 20.07 s versus 20.14 s. All witnesses, wet components, feature
  identities and dry data matched, but tetrahedron 5415 switched from the
  spatial rule to visible-face projection and its rule counter changed.
  The complete graph fingerprint caught this distinction. We kept the
  original routing and its provenance.
- **More memory for corner powers.** Quadrupling the permitted number of
  retained corner rows took 19.51 s against 19.93 s in a single matched
  2LYZ pair on core 13. The whole-process RSS peaks were similar. In the
  instrumented run all corner-row lookups together took 1.69 s. This trial
  gives little justification for a larger default cache.
- **Work distribution.** A 445-cell mixed tube took 2.37 s with one native
  worker (median of three), 2.81 s with a cold two-worker pool and 1.64 s
  with a persistent pool. The two proteins above give the separate molecular
  comparison. The [next experiment](https://git.uibcdf.org/MolI/topomt/issues/161)
  tracks whether sharing face and edge calculations across workers pays for
  the cost of moving their results.
- **GPU filters and reuse after atom motion.** A GPU broad phase would need
  certified bounds plus an exact fallback, with device transfers and impact
  on OpenMM included in timing. A frame cache can reuse a geometric decision
  only while its inequalities and mesh incidence stay valid after motion.
  A flip, split or close contact needs a fresh decision. These are design
  options with unmeasured trajectory performance. [Dynamics and timing protocol](../DFND/dynamic_topology.md)

## Replay

Start in the repository root with the development Python. Build the extension
offline using the commands in the [native pilot](../DFND/corrections/validation.md#measured-rust-clipping-pilot).
Set `dfn_clip` to the resulting library. Run each command separately under
the resource limits above. Run the first command at `7e4488c` and `355d1e4`
using the same earlier extension to isolate the effect of the Python filters.
On the new source, changing only the extension isolates the native kernel.
Omitting
`--rust-library` exercises the public Python implementation.

```bash
python -m devtools.benchlab.dry_prefilter --system 2lyz --rust-library "$dfn_clip"
python -m devtools.benchlab.tube_shared_faces --check-record --rust-library "$dfn_clip"
python -m devtools.benchlab.check_shared_faces catalog --rust-library "$dfn_clip"
python -m devtools.benchlab.protein_shared_faces --system 2lyz --rust-library "$dfn_clip" --compare-workers --check
```

The protein replay with no whole-cell filter verifies all original strict
graph fields. Use the separate `--check-reference` option on the tube
driver to query individual witnesses against its archived certificates.

## Source qualification

The targeted public DFND, BenchLab, query, lineage and documentation run
passed 114 tests. The native kernel passed all 46 selected shared-face,
support and wet/dry tests in its explicit benchmark context. Six Rust unit
tests passed, including grazing segments, different denominators at a shared
vertex, collapsed polygons and isolated free vertices. The targeted
reporting, tube-replay, coverage and dry-bank run passed 16 tests. The
updated tube CLI also replayed the six complete saved profiles. These
groups overlap.

Ruff, rustfmt, Clippy with warnings as errors, the configured local mypy
checks and the offline report and comparative-finding indexes passed. The
additional mypy comparison that also checks untyped function bodies reported
the same 22 diagnostics at the baseline and in the changed geometry modules.
Sphinx built HTML with one worker and warnings as errors using the installed
documentation extensions from the auxiliary topomt-dev environment. The
full project suite, wheel matrix and live protein MD timings remain outside
this source checkpoint.

### December 3 follow-up

The [worker experiment](dfnd_shared_supports_workers.md) measured the cost
of duplicate boundaries and the benefit of building each requested support
once. Its Rust kernel retains the exact atom frame and uses coordinate
windows for atomic supports. The [Python clipping study](dfnd_python_planar_clipping.md)
records the separate improvement available in an ordinary installation.
The timings above describe the earlier source revision.
