# Reference validator review, 14 December 2026

**Historical review.** See the [subsequent implementation](reference_validator_exact_geometry.md)
and its [measured scope](../evidence/reference_validator_geometry_2026_12_14/README.md)
for the current reader.

[Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41) ·
[Performance plan](reference_validator_performance_plan.md) ·
[Current BenchLab handoff](notebook_laboratory_checkpoint.md#where-to-resume-implementation)

**Decision.** Keep the independent reader as the reference for hard-sphere
connectivity, boundary patches and the particular volume requests it accepts.
Keep a separate verdict for each quantity. The next engineering priorities are
a reproducible hull check for the island, faster exact segment checks and reuse
of already verified geometry. No verifier, DFND policy, limit or reference
artifact changed in this review. All experiments below are exploratory.

## What warrants confidence

For a fixed probe the reader reconstructs clipped power cells from the actual
coordinates and expanded radii. It checks even the inequalities omitted from
the proposed support. A cell outside its owner's closed ball has the same
connected components as its free vertex and whole-edge graph by the
[convex cap argument](reference_validator_power_cell_construction.md#local-completeness-lemma-a-convex-polytope-outside-one-ball).
Intersections of cells are faces. Their free parts have vertex witnesses, so
gluing records both interior connections and contacts with the finite boundary.
Tangency blocks passage. A failed work budget gives no physical answer.

The [volume reader](reference_validator_edge_integration.md#arithmetic-records-and-trust-boundary)
reconstructs signed pieces and checks outward intervals for the requested
total and each region. Exact signs and certified enclosures serve different
purposes. The [original panel](reference_validator_checkpoint.md#original-total-and-region-precision-completed--2026-11-15)
covered 19 profiles, including six exact exclusions. A topology-only result
says nothing about volume precision. Neither result alone certifies moments,
motif boundaries, pocket names, dynamics or a different input representation.

The reader and strict DFND have separate implementations and decompositions.
Both rely on power geometry and the free skeleton. The strict engine already
uses owner powers on local edges in
[`probe_regions.py`](../../topomt/dfnd/core/probe_regions.py).
Preserve implementation diversity, analytic thresholds, direct segment checks
and independent subdivision bounds. Agreement cannot expose every shared
mathematical assumption. The BenchLab moment study itself uses DFND geometry
and interval primitives from the reference reader.

## Fresh serial replay

On Ixtlilton in `MolI_dev@3.14`, one logical CPU, idle scheduling, one thread,
2 GiB virtual address and 240 CPU seconds per calculation. Validator source
as at `dfa710b`, including the integer checks in `44d2733`. Read the three
JSON records for `blind_well_d12_r6` from the
[archived capsule](../evidence/reference_validator_larger_systems_v1/d12_complete_reference.zip).
A fresh process ran `Model.from_record`, `EdgeVerificationSession(model, certificate)`,
`advance(piece_budget=4096)` and `finish()`. Compare every returned field to
`reference.json`. Only `verifier_files_sha256` differed. One region, one
boundary patch, 1,433 signed pieces and resolved total and regional precision.

| Phase | Wall seconds | Process high water, KiB |
| --- | ---: | ---: |
| Load model, recheck hull and read certificate | 3.37 | 33,332 |
| Admit geometry, reconstruct and bind integration work | 25.43 | 44,052 |
| Numerical work and snapshot | 20.34 | 44,052 |
| Reduction | 0.05 | 44,052 |

The command took 49.42 s wall and 48.89 s user CPU. This one saved-proof
replay excludes proposal generation. The [2026-11-23 benchmark](../evidence/reference_validator_larger_systems_v1/README.md)
predates the current checks. Its four-worker improvements of 10.0% and 8.6%
apply to that batch. A present scaling estimate requires matched runs again.

A separate instrumented process loaded `topology_proposal.json`. Elapsed
time in `verify.power_cells.check` was 14.26 s including instrumentation.
Whole segments took 6.63 s, triple intersections 2.66 s, vertex checks
1.79 s, plane generation 1.39 s and edge reconstruction 1.22 s. Rebuilding
1,433 pieces in `assigned_faces` then took 8.39 s. These times belong to
the diagnostic run. Do not add them to the table.

## Island and the cost of validating a hull

The ordinary pilot stops at 192 facets. The island has 244. The 182 files
of the [original run](../shared_development_data.md#dfnd-comparison-checkpoint)
in `benchlab/closure-passage-island-controls-2026-12-05/` passed their recorded
checksums. The saved limits diff scoped the check to 244 facets and 2,391,444
triples. Both radii have identical serialized domains. At 1.4 Å the producer
log puts 172.58 s of its 180.90 s to proposal in the hull step.

The [reader](../../devtools/reference_validator/verify/polytope.py)
enumerates independent plane triples and tests each candidate against the
planes. Also, `hull_certificate` verifies its proposal and `HullDomain`
verifies it again during ordinary construction. Preserve independent
rechecking of every external record. Consider one verified immutable domain
within a process for an unchanged source, including across probe radii.

A restricted alternative checks the incidences of actual supporting faces.
For a full-dimensional hull, each distinct supporting plane through exactly
three noncollinear source positions defines a true triangular facet.
If every edge of this nonempty set occurs in two distinct facets, no adjacent
facet can be missing. Each hull edge has exactly two incident facets and the
facet adjacency graph of a convex polytope is connected. Euler's identity is
a useful extra check, insufficient by itself.

An isolated exact-integer test checked all center signs, triangle witnesses,
paired edges and the original vertex inventory. The island gave 124 vertices,
366 edges and 244 facets in 0.039 s. The deep well gave 50, 144 and 96 in
0.015 s. Removing one face was detected on both inputs. These times cover
the incidence test alone. A production reader still needs its full schema,
provenance, rank, canonical representation, volume, clipping and corruption
checks. Fall back to the existing bounded proof for duplicate centers,
coplanar face polygons, clips and unsupported cases. Preserve explicit
refusal when neither route is admitted. Do not change global limits to
make the island pass.

## An independent all-atom segment check

For an edge from $a$ to $b$ in a certified convex domain, set $d=b-a$,
$L=d\cdot d$. For each atom set $w=c-a$, $u=w\cdot d$,
$P=w\cdot w-R^2$. The minimum squared clearance polynomial is positive
exactly when the following comparison succeeds for every atom.

| Projection | Strict test |
| --- | --- |
| $L=0$ or $u\leq 0$ | $P>0$ |
| $u\geq L$ with $L>0$ | $P+L-2u>0$ |
| $0<u<L$ | $PL>u^2$ |

Scale coordinates and radii to integers with positive common denominators
before these operations. Include both domain checks on general queries.
Cell endpoints already checked against the complete domain can reuse that
fact. The all-atom route keeps the reader independent of the engine's
owner shortcut. The latter is valid inside an already verified cell because
every pairwise power difference is affine along the segment.

In the frozen well proposal, iterate each cell's edges with two free ends.
All 533 occurrences passed the existing checker, the integer comparison
and the owner test. There were 187 unique pairs. A separate replay of
these pairs took 6.98 s with the standard general predicate and
0.174–0.178 s for three runs of the all-atom integer arithmetic with
domain membership already established. Deduplication took 0.063–0.067 s
including reconstruction of the ordered answers from prepared balls.
The single-owner diagnostic took 0.029 s in the instrumented run.
These are isolated timings with different preconditions.

A second control used the box $[-10,10]\times[-3,3]\times[-4,4]$ nm.
Place atoms on the x axis at 0 for radius 4, at $(-6,6)$ for radii
$(4,4)$ or $(4,5)$, or at $(-6,6,-6)$ for radii $(4,4,4)$ or $(4,4,3)$.
Use shifts 0 and $1/3$ nm along x with probe $1$ nm and offsets
$0,\pm 2^{-80}$ or $0,\pm 3^{-50}$ nm respectively. For all 30
models first verify the full proposal. The three tests then agreed on
478 free, 88 tangent and 154 crossing edge occurrences with free ends.
This leaves degenerate segments, out-of-domain queries, permutations,
large denominators, malformed proofs and full-panel differential tests
for implementation. No prototype accepts a scientific result.

## What to improve next

1. **Reproducibility and time.** Make the 244-plane study replayable under
   an explicit bounded route. Compare incidence checks against the existing
   triple enumeration on admissible small hulls, including removed facets,
   truncated vertices and coplanarity. Verify identical planes, vertices,
   exact volumes and domain identity before reusing any hull.
2. **Independent integer arithmetic.** Keep all atoms and validate the
   segment primitive against the unmodified rational checker. Repeat the
   original 19 profiles, 25 controls, the two wells and the island. Measure
   the entire command and peak memory, including failures and resumes.
3. **Allocation and reuse.** The current well run peaked at 43.02 MiB.
   Start by avoiding repeated plane construction and vertex decoding between
   topology and `assigned_faces`. Retain only needed immutable data. Evaluate
   incremental canonical hashing of the frontier and release detached
   temporary records after checking. Keep source and kernel binding,
   independent saved reading, deterministic bytes and interruption tests.
   Bound any per-model cache by retained bytes. Count aggregate memory with
   children as well as process RSS. No memory reduction has been measured yet.
4. **Scale last.** Reprofile before considering Rust or more workers.
   The current [power-cell limits](../../devtools/reference_validator/power_contracts.py)
   include 256 atoms and 8,192 total vertices. The analytic reader admits
   4,096 signed pieces. Ordinary whole-protein validation remains open.

The selected tests passed in two serial batches, 82 tests for model,
predicates, hulls and hull sterics with a 50 CPU-second ceiling, then 98
for power cells, proof review, edge volume, topology controls, reprobe and
storage. The first combined attempt stopped at the steric capture guard
because its 240-second ceiling was too high. Repeating with the required
lower cap passed. Full-suite, platform and installed qualification remain
separate. No acceptance status of the [eight stages](reference_validator_performance_plan.md#implementation-sequence)
changes here.
