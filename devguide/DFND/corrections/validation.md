# How to verify the DFND correction

The question at each probe is whether two **specified free positions** can
reach each other inside the declared support. Equal region counts can hide
an incorrect assignment of exits. Check both the partition of free face
patches within each tetrahedron and the paths obtained by joining neighbors.
The [checkpoint](README.md) defines the model and intended graph.

## Resume with two distinct failures

The pilot samples the centroid and the interior sixteenths of each edge for
free witnesses. Its exact reference separately labels free positions in the
whole tetrahedron. The signs of those reference positions against the saved
cuts distinguish two reasons for missing a split.

| Start here | What the catalog already establishes | Next experiment and passing observation |
| --- | --- | --- |
| `holdout_001`, 1.8 Å | The cut from atoms 1 and 2 puts the two reference regions on opposite sides. The sampler reaches one side. Face 1–3–4 has a free patch in each region. | Construct witnesses from the free face patches using the input spheres. Check their strict all-atom clearance and opposite signs independently of the reference labels. Then repeat on `holdout_085`, `holdout_096` and `holdout_098`, which also have cuts that distinguish their regions. |
| `holdout_023`, 1.0 Å | The reference has two regions. The pilot produces **zero covered cuts**. More samples against those same cuts have no way to distinguish the two regions. | Trace the exact visible-face calculation, recover both region-to-patch assignments, and exercise the fallback in the proposed classifier. Evaluate any new separator against this result. |

Two further cases, `holdout_014` and `holdout_099`, each have one free
region and zero sampled witnesses. Retain them as controls against declaring
a tetrahedron empty. The [catalog queries](pilot.md) recover the inputs,
region representatives, cuts and face patches for all seven cases.
Once examined during development, these 100 profiles are regression data.
Use a fresh independently generated cohort to assess revised filters.

## Local acceptance

1. Read the same source coordinates, atomic radii, probe, obstacle set and
   strict-contact convention in both calculations. Keep native local capacity
   and tolerance fields available as diagnostics. Include a case in which an
   additional atom changes the power-center decision.
2. For each nondegenerate tetrahedron return the complete region count, the
   partition of each face into free patches and the owning region of each
   patch. Retain the incidence of each free edge interval with the adjacent
   face patches. Compare partitions by physical membership, allowing arbitrary
   ordering or renaming of region IDs. Preserve enclosed regions with zero exits.
3. Give every proposed separation a covered cut and strict free witnesses, or
   an exact component proof. A filter may return *unresolved*. Run the exact
   route for that case before returning a complete answer. Verify the full
   output against the independent checked 3D reference on all 183 profiles.
4. Check atom relabeling, permutation of tetrahedron vertices, rigid motions,
   heterogeneous radii and near-tangent closures. Bracket B's irrational
   threshold with exact inputs and use its analytic contact result for
   equality. Keep exactly flat mesh rows identifiable as lower-dimensional
   geometry when assembling neighboring cells.

## Acceptance on assembled systems

| Control | Required physical observation |
| --- | --- |
| [Six-carbon separated gates](../../../docs/content/benchlab/synthetic/separated_gates/index.md) | At 1.0 Å the AB and BC gate points connect inside B. At 1.4 Å B and D each split, A and C each have one region, and AB and BC are in different regions of B. The finite hull has two free regions. Check the six face-patch incidences of B explicitly. |
| [16-carbon parallel passages](../../../docs/content/benchlab/synthetic/parallel_passages/index.md) | At 1.0 Å all 28 solid tetrahedra have one region and the finite hull has one. At 1.4 Å 14 tetrahedra split. Recover two separate longitudinal paths and two hull regions. Check shared-patch correspondence across the repeats and account for the three exactly flat rows. |
| [Regular tetrahedron](../../../docs/content/benchlab/synthetic/regular_tetrahedron/index.md) | At 1.2 Å four face patches connect through one interior region even though every edge is blocked. At 1.4 Å one region survives with no free face. At 1.7 Å the tetrahedron is empty. |
| [Isolated controls](../../../docs/content/benchlab/synthetic/isolated_tetrahedron_connectivity.md) | At 1.4 Å B and Detour share the same six edge interval counts and have two and one regions respectively. Recover the off-center cut in `offset_B` and all six regions in `six_regions` for both radius assignments. Six is an observed count. |
| [Narrow straight tube](../../../docs/content/benchlab/synthetic/tube_reference_comparison.md) | At 1.4 Å, 402 of 445 tetrahedra are empty and all 43 habitable tetrahedra are connected. Preserve the verified bent passage. If the algorithm emits a centerline, check entire segments against all atoms. Five segments of the baseline native centerline collide. |
| [Twin hexagonal pores](../../../docs/content/benchlab/synthetic/twin_hexagonal_pores/index.md) | At 1.4 Å the two lumens are already separated in DFND. Recover two finite-hull regions with two end patches each. The 12 exterior `OpenConcavity` candidates belong to a separate interpretation question. |

The last two systems serve as integration controls outside the SQLite pilot.
Keep hull contacts on each region before introducing an exterior-solvent node.
Otherwise a trip out of one opening and back through another can appear to be
an internal connection. Inspect the raw graph, public feature identities and
recoverable supports against the same patch and path witnesses.

## Evidence for a production change

Record the geometry revision, probe and policy, how many cells each rule
settles, how many need exact fallback, and how many distinct faces are
computed. Measure elapsed time and peak memory for the complete query,
including patch construction and gluing, on the same inputs as the baseline.
The pilot measures geometric coverage. Protein prevalence, end-to-end speed
and a native/public graph correction are open.

Run the current executable controls from the checkout root.

```bash
python -m pytest tests/test_benchlab_tetrahedron_connectivity.py \
    tests/test_benchlab_separated_gates.py tests/test_benchlab_parallel_passages.py \
    tests/test_benchlab_twin_hexagonal_pores.py
```

The case tests exercise the baseline and its independent references. When
changing native behavior, first add tests for the required patch assignments
and paths above, then follow each result through `Topography`.


## Native query receiving

`shared_faces` is an explicit public DFND query on the received binary64 nm
coordinates, individual radii and probe. The source predicates lift them
onto a common integer lattice and preserve rational signs. The independent
checker builds and verifies its own power decomposition from the atomic balls.
The native solver has no dependency on the checker or the frozen catalog.

* All 183 SQLite profiles matched the full partition of face-patch witnesses
  into local regions, including isolated regions. One used the empty bound,
  38 used the interior power center and 144 used the visible faces.
  Catalog SHA-256 is
  `ac3eb94420923a97151bbd5a21b8537bd173adc90234e03781d103a8dcb0fdfc`.
* Fresh whole-hull checks matched both partitions and the owning component of
  every hull-face witness for the seven regular, six-carbon and 16-carbon
  profiles. At 1.4 Å B has three exits on either side of its blocked section.
  Both public parents retain their own local region IDs. On the 16-carbon
  control 14 cells split and the three exactly flat rows have no graph nodes.
* On the narrow tube at 1.4 Å the Ar input had 402 empty cells and 43 singletons.
  The C/N/O/S cycle had 388 empty cells and 57 singletons. The checker assigned
  every native node and both hull-face witnesses in each system to one finite
  region with two distinct openings. The input digests over little-endian nm
  centers followed by radii are
  `9cda0db27d818de506d3f5e29519888e95a48ea026e8d710f9ef794a75afc346` (Ar)
  and `e4187d3e99acb645e1616ff141d3415b264f8fa84d7f59be2342e1bd5313150b` (mixed).
* The public strict graph on these tubes gives one Channel each. Membership
  and hull ownership qualify finite connectivity. The strict query emits no
  carrier-center skeleton. The previously observed five blocked segments
  belong to the historical local-capacity skeleton. Path construction and
  the scope of [Forgejo #136](https://git.uibcdf.org/MolI/topomt/issues/136)
  remain separate from this query qualification.

The subsequent six-profile replay uses the original argon models for both
straight tubes, including their two exclusion controls. It checks the native
node and hull-patch partitions against the archived independent topology
certificates and reports matched timings before and after the exact
atom-search optimization. [Two-tube comparison](../../../docs/content/benchlab/synthetic/tube_reference_comparison.md#strict-probe-center-connectivity)

The twin-pore control exercises two triangulations of the same interface. Its
128-atom mesh has 519 rows, including 67 exactly flat rows. There are 176
positive-area coplanar triangle overlaps. Native assembly checks exact
coverage on both sides and retains a crossing only through a free piece of
the common polygon. It returns two public Channels with two hull openings
each. Independent whole-hull location matched all 274 local region witnesses
and all 16 contributing hull-face witnesses. There were 180 empty, 270
single-region and two split solid tetrahedra. One CPU took 3.91 s for the public
query and 74.97 s for independent construction, checking and location.
Input coordinates/radii SHA-256:
`4f663a9918a3f8076a16b41edb8ec2c55eeb702fa9617c53ee99306df2e83b6f`.

### Mixed-tube timing

One CPU, one numerical-library thread, niceness 10 and a 4 GiB address-space
ceiling. The model had 81 atoms and 445 solid tetrahedra. Each timing includes
fresh mesh construction, the query and public feature promotion from the
already received system. The three repeated queries for each policy ran in
alternating order in one warm process.

| Public query | Wall times (s) | Median (s) |
| --- | --- | ---: |
| Local capacity | 0.7980, 0.7713, 0.9700 | 0.7980 |
| Strict shared faces | 14.4087, 14.6295, 14.5503 | 14.5503 |

A separate matched run took 14.5128 s for the adaptive query and 22.7415 s
with 3D clipping forced in every tetrahedron. All local patch incidences,
global components and openings matched. The adaptive query evaluated 624
of 913 faces and 87 edges. It resolved 206 cells with the empty bound, 131
with visible faces and 108 in full 3D. The process peak after adaptive
construction was 302,784 KiB, rising to 319,460 KiB after the full-3D run.
These are process high-water marks including imports and input receiving.
The independent mixed-tube whole-hull construction, check and witness
location took 110.99 s in a separate run. It is outside both native timings.

### One frame on two CPU workers

The development pilot assigns two contiguous tetrahedron blocks from **one**
frame to two spawned workers. Each block computes its own exact local
partitions. The parent joins them by their rational face-patch witnesses and
constructs the hull, opening ownership, identifiers and public features.
The pilot compares all graph fields except work counters against a fresh
serial result and compares the public parent keys. It is a developer benchmark
option, `--compare-workers`; the public query uses one worker.

On the mixed tube a matched run took 14.6181 s serial, 10.3903 s including
worker startup and 9.5542 s with the pool already running (1.53× vs serial).
Both workers processed the same frame. They and the parent built the 711
distinct edge/face supports with 62 repeated builds across caches. Each
process stayed below 325,000 KiB peak RSS. Shared pages make a sum of process
high-water marks an unsuitable measure of physical allocation. The process
group had two distinct CPU cores, one numerical-library thread per process,
niceness 10 and a 3 GiB address-space ceiling per process. This is one cold
and one warm measurement. A production scheduler, scaling to other worker
counts and multiworker latency on proteins remain unqualified.

A separate deterministic CPython profile restricted to serial region-graph
construction measured 31.66 s under instrumentation. The 48,057 calls that
clip convex supports accumulated 26.45 s, including arithmetic. The 108
full spatial constructions accumulated 24.83 s; these times overlap. Integer
GCD alone used 7.55 s of self time. Uninstrumented wall times appear above.

### Measured Rust clipping pilot

The [development crate](../../../devtools/benchlab/rust_clipping/src/lib.rs)
clips the candidate power cells together for each interval, triangle,
tetrahedron or planar overlap polygon. The native kernel uses homogeneous
coordinates with arbitrary-precision integers, including exact intersection,
side tests and the cap polygon. PyO3 transfers one batch per support and
releases the GIL for clipping. In this first pilot Python retained the
obstacle inventory, free skeleton, local regions, hull assembly and public promotion.
The [later support study](../../archive/dfnd_support_acceleration.md) measures
the extension that also classifies the free skeleton and the public Python
filters that can certify a covered face before clipping. The extension is
loaded explicitly by the developer benchmark from a compiled library; it adds
no compiled dependency to the public installation.

| Complete mixed-tube query | Wall time (s) |
| --- | ---: |
| Matched Python serial query | 14.8715 |
| Rust clipping, one core, three runs | 4.6707, 4.5688, 4.7793 |
| Rust clipping, two workers including startup | 4.3325 |
| Rust clipping, two persistent workers on the same frame | 3.0580 |

Serial Rust clipping gave a 3.18× end-to-end speedup against the matched
Python query (median 4.6707 s). The warm two-worker run was 4.86× faster
than serial Python. The two workers and parent made 62 repeated edge/face
builds. Each process had a reported peak below 353,000 KiB. The exact serial
graph including all witnesses, work counts and public feature identities
matched. With two workers all scientific fields and identities matched;
cache counters have a different meaning across processes.

On the twin-pore control the matched Python query took 3.9720 s and the
serial Rust pilot took 2.4612, 2.3748 and 2.3653 s. The complete graph,
including all coplanar seam records and the two Channel identities, matched.
This second input gives a smaller speedup.

The [subsequent protein pilot](protein_pilot.md) measures additional exact
reductions in the atom search on 1CRN and 2LYZ and replays the public
identities and complete molecular graphs against this implementation.

All 183 archived region-to-face-patch profiles also passed when the Rust
extension supplied the clipped cells. Tests exercise a just-closed interval,
an external fifth atom, opposite triangulations, disjoint local exits, frame
tracking and live synthetic OpenMM receiving. The performance numbers belong
to one fixed 81-atom input. The subsequent molecular pilot measures serial
protein latency. Installed Rust delivery and GPU performance remain unqualified.

Build in the selected Python environment. The following Linux example uses
an explicit target to make the extension location predictable. Limit the
two-worker command to two admitted cores.

```bash
cargo test --offline --locked -j1 --manifest-path devtools/benchlab/rust_clipping/Cargo.toml --target-dir /tmp/topomt-dfn-target
cargo build --release --offline --locked -j1 --features extension-module --target x86_64-unknown-linux-gnu --manifest-path devtools/benchlab/rust_clipping/Cargo.toml --target-dir /tmp/topomt-dfn-target
dfn_clip=/tmp/topomt-dfn-target/x86_64-unknown-linux-gnu/release/lib_dfn_clip.so
python -m devtools.benchlab.check_shared_faces catalog --rust-library "$dfn_clip"
python -m devtools.benchlab.check_shared_faces mixed_tube --rust-library "$dfn_clip" --compare-workers
```

### Temporal receiving

A fixed-probe four-frame synthetic regression has component counts 1, 2, 2
and 1. Both split branches keep their atom-defined support identities through
a rigid translation. The existing lineage helper records one split and one
merge. A separate OpenMM 8.6.1 smoke uses the Reference platform, six ballistic
particles, fixed radii and a fixed 0.18 nm probe. A positions-only reporter
runs the geometric query during integration. At steps 1–5 it receives finite
region counts 1, 1, 1, 2 and 2, as predicted from the shrinking geometry.
The synchronous test measures correctness of frame receiving; it supplies no
protein timing. Symmetric siblings can require frame-local witnesses. Molecular
trajectory throughput, Delaunay-flip correspondences and kinetic interpretation
remain open. [Tracking design and acceleration experiments](../dynamic_topology.md)

### Replay

Run these individually with the shared-host resource limits. The reference
checker constructs a new whole-hull certificate for each selected system.
The `--compare-spatial` and `--compare-local` options time actual public calls.

```bash
python -m devtools.benchlab.check_shared_faces catalog
python -m devtools.benchlab.check_shared_faces separated_gates --probe 1.4 --check-reference
python -m devtools.benchlab.check_shared_faces parallel_passages --probe 1 --check-reference
python -m devtools.benchlab.check_shared_faces twin_hexagonal_pores --check-reference
python -m devtools.benchlab.check_shared_faces argon_tube --check-reference
python -m devtools.benchlab.check_shared_faces mixed_tube --compare-workers
python -m devtools.benchlab.check_shared_faces mixed_tube --check-reference --compare-spatial --compare-local
python -m pytest tests/test_dfnd_shared_faces.py tests/test_dfnd_lineage.py
```

The selected query, registry, identity, centerline, lineage, public API,
BenchLab, documentation, reporting and attribution checks passed on the source
checkout (203 passed, one existing local-capacity fixture skipped). All 15
shared-face tests also passed with the Rust extension providing the exact
clipping, and both Rust unit tests passed. Ruff, rustfmt, Clippy and the offline
report and comparative-finding indexes passed. The Sphinx HTML build used one
worker, with warnings treated as errors. The active development Python used
the already-installed documentation extensions from the auxiliary topomt-dev
environment to supply MyST-NB. A focused mypy comparison over the existing
DFND modules found 70 diagnostics versus 76 at the starting revision and no
new diagnostic messages. These checks do not qualify an installed Rust wheel
or the complete project test matrix.
