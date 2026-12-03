---
summary: Reduce repeated geometric work in the public strict DFND query and the common substrate.
issue: https://git.uibcdf.org/MolI/topomt/issues/167
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_support_filters.py::test_exact_neighborhood_rows_survive_growth_eviction_and_replaced_sites
normative:
blocked_by: []
supersedes: []
---

# Reducing repeated geometric work in DFND

An instrumented public Python query on the pinned 2LYZ frame took 34.83 s.
It spent 16.38 s clipping 203 tetrahedral interiors, 9.93 s on 3,217 face
requests and 0.93 s on 525 edge requests. The boundary-request times include
1,314 supports covered by the existing vertex-ball predicates. The requests
that reached candidate selection produced 1,393 misses in the full power-row
cache. A separate instrumented pass spent 0.85 s fully reading 1,299
lower-power queries.

## Adopted changes

- For a spatial power cell, perform clipping with primitive homogeneous
  integer points. Cache one crossing per undirected edge for the current plane,
  including edges traversed in opposite directions by adjacent facets. Compute
  the convex section in the projected plane with exact orientation signs.
  Decode only final vertices to rational Cartesian coordinates. A cut can
  retain a whole facet, a segment, a point or an empty cell.
- Evaluate power once per shared vertex in a clipped support. Two owning cells
  have equal power on their intersection. The segment minimum between free
  vertices uses integer numerators and the same strict comparison with zero.
  The smallest Cartesian witness still names each connected free piece.
- For selections with at least 512 distinct centers, use a frame-local spatial
  index and an LRU of exact power rows by corner. With squared maximum
  expanded radius $W$, a site of power at most $U$ at corner $v$ satisfies
  $\|v-c_i\|^2\le U+W$. Query the corresponding integer box and apply the exact
  cutoff. The union of these complete rows contains all candidates of the
  original corner rule, including equality. Compute any missing powers at other
  corners for the selected sites. Grow a previously cached squared search
  radius conservatively, retain at most 65,536 powers and evaluate all sites
  directly when the search spans too many bins. Use the analogous bound
  from the [native lower-power search](dfnd_native_lower_power_search.md) for
  rational query points, and return hits in their original site order.
  Crambin's complete rows were faster than indexed rows. The 512-site crossover
  is an implementation choice between the two measured selection sizes.
- Batch the common four-vertex bare-volume estimator in blocks of up to 128
  tetrahedra. Check one sphere at a time against samples, stream the three
  coordinate differences, and exclude degenerate cells before evaluating the
  lattice. Preserve the scalar multiplication, addition and inclusive
  comparison at sample contact. The same calculation serves both connectivity
  policies and both clipping engines.

## Other strategies measured

| Strategy | Observation and disposition |
| --- | --- |
| One spatial box for an entire support | In the 2LYZ stand-alone candidate replay, collecting site powers for a single enclosing box took 3.71 s. Full rows took 3.38 s and cached corner neighborhoods took 1.01 s. On 1CRN those three times were 0.72, 0.22 and 0.24 s. The selected small and large paths follow these observations. Exact candidate rows agreed. |
| Scan versus spatial search at the equal-power point | Over all 1,299 2LYZ requests, fully reading the lists took 0.94 s for the full scan and 0.27 s with the integer index. Exact ordered lists agreed. |
| Subdivide supports to certify coverage by a union of balls | Split each segment in two, each triangle in four and each tetrahedron into four corner tetrahedra plus four filling the central octahedron. A ball covers a subsimplex if it contains all its corners. At an edge midpoint, four times the power is twice the sum of the endpoint powers minus the squared edge length. The certificate found 74 of 253 dry edges, 223 of 974 dry faces and 23 of 115 dry interiors among 2LYZ supports reaching the full clipping path. All certifications agreed with the full exact skeleton. The native prototype reduced total support construction by about 0.13 s out of 3.49 s across three paired trials. It also skipped recoverable owner geometry. All 974 dry faces had owner IDs in the original partition. Deferred materialization would be needed to preserve that detail. The experiment remains outside the query. |
| Reduce the cost of native rational normalization | Started the common divisor from the homogeneous denominator and stopped when it reached one. Complete owner records agreed on 2LYZ. Across three paired trials the timings overlapped in all support dimensions, so the Rust kernel retains its existing normalization. |
| Batch the estimator with one full distance tensor or terminate obstacle visits at first hit | On 2LYZ the original loop took 0.61 s. A full distance tensor took 0.26 s and scalar early exit in warm Numba took 0.24 s, after a 1.23 s first call. Streaming the three coordinate arrays and one sphere at a time took 0.078 s. Every output array agreed bit for bit. |

Additional opportunities are bounded by the current evidence. The batch size
of the local estimator changes sample memory traffic without changing the mesh.
Reusing the Delaunay mesh and atlas within a query already preserves atom
identities. Reusing a triangulation across changing conformations would need
to check flips and degeneracies and refresh the power geometry. The tested
two-worker native pilot compares per-frame scheduling on the same worker
budget. The serial preparation, PDB receiving and promotion limit how much
additional support workers can save. A floating-point GPU implementation
would require an exact fallback for unresolved signs, and arbitrary-precision
native performance on GPU was not measured. The distinct four-impermeable-face
tetrahedron filter remains tracked under [Forgejo #158](https://git.uibcdf.org/MolI/topomt/issues/158).

## Verification and replay

The [measurement record](../DFND/corrections/repeated_geometry_work_2026_12_03.json)
contains separate first and repeated timings, full fingerprints, peak resident
memory and the scoped trials. The denominator for every speed comparison is
the previous TopoMT source at `9244c8f`. The native measurements on each side
use the same compiled Rust kernel. The two fresh-process comparisons per
one-worker path each rebuild the same PDB frame twice. Two-worker rows
represent one before/after pair. Tests used one numerical-library thread and
process affinity on the shared machine.

| Protein | Engine | First query (s), before → after | Repeated query (s), before → after | Peak RSS (MiB), before → after |
| --- | --- | ---: | ---: | ---: |
| 1CRN | Python | 10.55 → 4.97 | 9.49 → 4.20 | 416 → 414 |
| 2LYZ | Python | 37.92 → 15.57 | 36.01 → 15.28 | 710 → 710 |
| 1CRN | Rust, one worker | 3.43 → 3.33 | 2.61 → 2.54 | 400 → 400 |
| 2LYZ | Rust, one worker | 10.61 → 11.85 | 10.05 → 9.53 | 639 → 637 |
| 1CRN | Rust, two workers | 3.45 → 3.46 | 2.51 → 2.43 | 407 → 410 |
| 2LYZ | Rust, two workers | 8.85 → 8.16 | 8.20 → 7.62 | 674 → 677 |

The two current first queries on native 2LYZ with one worker took 10.08 and
13.61 s. The warm calls in those processes took 9.66 and 9.41 s. The local
sampling benchmark isolates the speedup shared by native and Python.

```bash
python -m devtools.benchlab.frame_preparation 2lyz --repeats 2 --check
python -m devtools.benchlab.frame_preparation 2lyz --repeats 2 --check --rust-library "$dfn_clip" --workers 2
python -m devtools.benchlab.tube_shared_faces --check-record --check-reference
python -m devtools.benchlab.check_shared_faces catalog
python -m devtools.benchlab.check_shared_faces separated_gates --check-reference
python -m devtools.benchlab.check_shared_faces twin_hexagonal_pores --check-reference
```

The full frame fingerprints cover geometry arrays, flags, raw graph, public
features and relations, and dry banks. Direct controls compare exact candidate
rows, strict tangency, spatial clipping through dimension changes and sample
contacts at adjacent binary64 values. The ordered owner cells, free labels
and canonical witnesses also matched in a direct replay of 469 edges, 1,959
faces and 203 interiors on 2LYZ. The protein pilot compares one conformation per
PDB. The independent certificates apply to the specified synthetic inputs.
Throughput over a changing trajectory is a separate measure.

The wider DFND regression selection ran 566 tests in bounded groups, with
551 passing and two skipped. Its 13 failures reproduced two existing groups.
All four historical raw characterization hashes had the same mismatches on
the unchanged baseline and the updated source. Their investigation remains
under [Forgejo #74](https://git.uibcdf.org/MolI/topomt/issues/74). Nine tests of
stored input context also failed on both revisions with the current MolSysMT
default for appending trajectory frames. With the explicit `in_place=True`
calls from [Forgejo #153](https://git.uibcdf.org/MolI/topomt/issues/153)
applied to a temporary copy of the fixture, all 16 context tests passed.
