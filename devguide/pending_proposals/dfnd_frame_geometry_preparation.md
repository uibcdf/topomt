---
summary: Reduce frame geometry setup cost while preserving owner-specific face diagnostics.
issue: https://git.uibcdf.org/MolI/topomt/issues/163
status: open
opened: 2026-12-03
closed:
severity: medium
verification: measured
area: [dfnd, performance]
guard:
normative:
blocked_by: []
supersedes: []
---

# Preparing the geometry of a DFND frame

One instrumented native 2LYZ query spent 4.99 of 16.02 s receiving the
protein and preparing its substrate. Geometry initialization occupied 4.03 s
within that interval. Checking the opposite vertex against the face plane
occupied 1.57 s. Gate, residence and solvent-estimate batches accounted for
another 0.22, 0.72 and 0.58 s respectively. Separately, constructing the
exact atomic supports in the strict query took 7.11 s. A second, smaller
structure and both sets of nested timings are in the [worker study](../archive/dfnd_shared_supports_workers.md)
and its [receipt](../DFND/corrections/shared_support_workers_2026_12_03.json).

Start with the existing scalar `_gate_intrusion_suspect` and inspect the
immutable geometry produced before the strict query. Test whether the two
owners of a face can reuse its plane calculation. Their respective opposite
atoms, radii and diagnostic flags can differ. Compare bounded vectorized
batches and shared plane storage, measuring the complete public query. Include
degenerate faces and distances near the numerical decision boundary.

Acceptance requires agreement of both owner flags and all recoverable
probe-independent measurements, the default local-capacity result and the
strict wet and dry graphs. Reuse the frozen tube profiles and both protein
frames. Record fresh and repeated query latency and peak memory. A measured
decision to keep the existing implementation also closes the experiment.
