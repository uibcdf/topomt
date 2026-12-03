---
summary: Measure single ownership of shared face and edge calculations across DFND workers.
issue: https://git.uibcdf.org/MolI/topomt/issues/161
status: resolved
opened: 2026-12-02
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_shared_support_schedule.py::test_each_boundary_is_built_once_across_batches_with_identical_seam_graph
normative:
blocked_by: []
supersedes: []
---

# Sharing strict edge and face results between workers

## Starting point on December 2

In the two-process experiment, crambin repeated 121 support constructions
for 1,237 distinct supports. Lysozyme repeated 350 for 3,742. A persistent
pool reduced total latency by 17% and 16%, respectively. That experiment
counted the duplicated supports. Their construction times motivated the
comparison below. [Matched serial and parallel study](dfnd_support_acceleration.md#two-workers-on-one-frame)

## How

Compare the current contiguous split with spatially grouped tetrahedra and
one-owner batches of shared supports. Measure computation avoided, transfer
and assembly costs, per-worker load, peak memory and complete public latency
on the two pinned protein frames and the split-gate and coplanar controls.
Begin with two workers on separate physical cores. Use the existing
[protein worker replay](../../devtools/benchlab/protein_shared_faces.py).

## Acceptance criteria

Preserve source atom mappings, wet connectivity, exact witnesses, openings,
promoted identities and every dry bank, face adjacency, interface and motif.
Record cold and warm repetitions against the serial route. Adopt a scheduling
change only if its end-to-end benefit survives its coordination costs.
A measured negative outcome also resolves the experiment. Real-time analysis
of a molecular trajectory requires its own frames and integration timing.

## Result on December 3

The development Rust extension now accepts an immutable atom frame. For a
support with corner-power bound $U$, any candidate owner at a corner must
lie within $\lfloor\sqrt{U+\max_i R_i^2}\rfloor$ integer lattice units of
it on each Cartesian axis. The kernel searches the shortest coordinate
interval enclosing those corner windows, tests the other axes and evaluates
exact powers. It preserves sites tied at the bound and the original order
of coincident-site representatives. It retains the clipped cells and locates
a supplied point by exact power comparison and radial projection. The graph
requests canonical witnesses. Detailed cell geometry remains available
when inspected. Constructed coplanar overlap polygons still take the
polygon route. [Native source](../../devtools/benchlab/rust_clipping/src/atlas.rs)

Three layouts used this same compiled kernel. The first two distribute
tetrahedra between separate processes and restore their original mesh order.
Spatial grouping bisects the largest extent of the tetrahedron centroids.
The shared layout plans 128 tetrahedra at a time and submits groups of eight
supports to two threads. The native arithmetic releases the GIL. Each face
and edge is assigned once and stays available for the next batch and hull
assembly. A spatial interior is needed by its own tetrahedron only. All
workers read the same atom frame. No geometric decision passes from one
molecular frame to the next. [Scheduler](../../devtools/benchlab/dfn_frame_workers.py)

### Timing a complete public query

Each trial starts with the pinned PDB and ends with `Topography`. The
scientific comparisons run after the clock stops. Both inputs select heavy
protein atoms and a 1.4 Å probe. The host has two ten-core Xeon E5-2630 v4
sockets. Runs used one numerical-library thread, niceness 10 and a 4 GiB
per-process address-space ceiling. Serial before/after pairs used CPU 14.
Two-worker trials used cores 12 and 13. Other work could run on the host.
The [raw measurements](../DFND/corrections/shared_support_workers_2026_12_03.json)
retain all trials, source and library identities, elapsed times and process
memory high-water marks.

Three matched single-core trials per revision used the previous and current
native libraries. These medians include the entire first public query.

| Protein | Previous median | New median | Time saved |
| --- | ---: | ---: | ---: |
| 1CRN | 6.02 s | 5.18 s | 14.0% |
| 2LYZ | 20.51 s | 15.61 s | 23.9% |

Using the previous native library on the new Python source alone took
6.00 s on 1CRN and 20.64 s on 2LYZ in separate single trials.

For the layout comparison each new parent first receives a serial graph for
verification. The first pool query starts the workers in that initialized
parent. Each pool then computes two more queries of the same frame. The
table gives medians from two independent pools of each kind, first / warm
in seconds. The count in parentheses is the number of repeated boundary
constructions per query.

| Layout | 1CRN, 1,237 distinct edges and faces | 2LYZ, 3,742 distinct edges and faces |
| --- | ---: | ---: |
| Contiguous halves, processes | 5.50 / 4.38 (121) | 14.42 / 13.19 (350) |
| Spatial halves, processes | 4.75 / 3.73 (97) | 12.94 / 11.98 (214) |
| Shared supports, threads | 3.40 / 3.59 (0) | 11.97 / 11.65 (0) |

In the first warm 2LYZ contiguous replay, the two blocks took 5.7 and
2.9 seconds in the second pool. Its repeated support builds accounted for
1.17 worker-seconds. Spatial grouping brought the blocks to 4.34 and 4.25 s
and repeated work to 0.94 worker-seconds. In the shared layout the threads
spent 3.63 and 3.68 s building their batches in that replay, over 3.96 s
of wall time. The receipt records elapsed dispatch-to-receipt time for
the process splits. It includes worker startup on the first call, transfer,
computation and receipt. Duplicate service time is measured on the worker
that built the extra copy. It cannot be subtracted directly from wall time.
The largest observed parent high-water marks on 2LYZ were 819, 880 and
871 MiB respectively. Process splits also had two child processes. Parent
and child high-water marks cover each process lifetime and may occur at
different times.

For a direct comparison of one and two native workers, each fresh Python
interpreter creates its development context, makes its first public query
and repeats that query twice. Both settings use the same two-core affinity.
Each query rebuilds the mesh and supports. No preliminary serial reference
query warms the parent. The check covers both complete graph fingerprints.

| Protein | Native workers | First public query (two trials) | Repeated query (four trials) |
| --- | ---: | ---: | ---: |
| 1CRN | 1 | 5.08 s | 4.49 s |
| 1CRN | 2 | 4.49 s | 3.58 s |
| 2LYZ | 1 | 15.89 s | 15.68 s |
| 2LYZ | 2 | 13.67 s | 12.59 s |

The single-owner layout gives the lowest medians in the two measured protein
comparisons. Its warm 2LYZ times overlap those of the spatial split. It is
available as an explicit setting of the development extension. The public
Python route also gained speed in its [separate study](dfnd_python_planar_clipping.md).
Only one distinct conformation per protein was measured.

An instrumented one-worker 2LYZ query spent 7.11 of 16.02 s in atomic
supports and 4.99 s receiving the frame and preparing its substrate.
The latter includes 1.57 s checking the opposite atom against its face.
The receipt includes the nested times for both proteins. Reusing
per-face geometry while preserving the two owner-specific flags is tracked
in the [frame preparation study](../pending_proposals/dfnd_frame_geometry_preparation.md).

### Physical and numerical checks

- Both Python and Rust reproduced the archived region-to-face partitions of
  all 183 local validator profiles. The six-atom split-gate control retained
  two components and two hull openings. The independent whole-hull checker
  located all six region witnesses and all twelve hull-face witnesses.
- The twin-pore control exercised 176 coplanar overlaps. The checker located 274
  region witnesses and 16 hull-face witnesses, with two connected regions and
  four openings. The shared layout reconstructed the complete serial graph,
  including its work counters and every seam.
- Both routes reproduced all six archived profiles of the narrow and wide
  tubes, including the dry graph. On 1CRN all 1,839 dry tetrahedra and
  3,571 dry adjacencies survived. On 2LYZ the corresponding counts are
  5,781 and 11,165. The checks also cover atom supports, interfaces, motifs,
  openings and public identities. The protein hashes establish equivalence to
  the pinned computations. The independent physical checks are synthetic.
- The regression suite exercises a fifth atom, intersecting and sealed
  supports, duplicated centers, unequal radii, strict contacts and rational
  point locations on edges, triangles and tetrahedra, including translations
  by $2^{77}$ lattice input units. A four-seam test makes every tetrahedron
  its own batch and counts every constructed boundary.

The selected public DFND, lineage, query, study and documentation run
passed 129 tests. The native-context run passed 56 selected tests, and the
Rust crate passed nine. The final targeted Python run covering the scheduler,
support filters and tube replay passed 21 tests. The reporting and BenchLab
check passed eight. These groups overlap. Ruff, local mypy, rustfmt, Clippy,
the offline report indexes and the warnings-as-errors Sphinx HTML build
passed. The build from the committed native source reproduced the SHA-256
of the release binary used for measurements. Release wheels, the full
project suite and protein trajectory throughput have separate qualification.

### Replay

Build the extension using the [offline release instructions](../DFND/corrections/validation.md#measured-rust-clipping-pilot).
Set `dfn_clip` to that library and admit the cores and memory before running.
The first command performs a single query from the development entry point.
The second verifies the serial result and records first and repeated pool
queries. Repeat with `spatial` and `contiguous` to compare processes.

```bash
python -m devtools.benchlab.protein_shared_faces --system 2lyz --rust-library "$dfn_clip" --native-workers 2 --check
python -m devtools.benchlab.protein_shared_faces --system 2lyz --rust-library "$dfn_clip" --compare-workers --worker-layout shared --warm-runs 2 --check
python -m devtools.benchlab.check_shared_faces separated_gates --rust-library "$dfn_clip" --compare-workers --worker-layout shared --check-reference
python -m devtools.benchlab.check_shared_faces twin_hexagonal_pores --rust-library "$dfn_clip" --compare-workers --worker-layout shared --check-reference
```

To retain the pool for a sequence of development queries, use
`with native_clipping(library, workers=2):` around the usual
`tpm.get_topography(...)` calls in a dedicated process. This context temporarily
selects DFND operators for the process. Routine installations use public Python.
The direct timing table can be reproduced by running the following in a fresh
interpreter for each worker count and protein, with `dfn_clip` in the environment.

```python
import os
from pathlib import Path

from devtools.benchlab.dry_prefilter import geometry_record
from devtools.benchlab.protein_shared_faces import _check_record, run
from devtools.benchlab.rust_clipping import native_clipping

with native_clipping(Path(os.environ['dfn_clip']), workers=2):
    for _ in range(3):
        result = run('2lyz', inspect_topography=geometry_record)
        _check_record(result)
        print(result['dfnd_seconds'], result['dfnd_peak_rss_kib'])
```
