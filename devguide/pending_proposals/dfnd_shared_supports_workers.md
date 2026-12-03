---
summary: Measure single ownership of shared face and edge calculations across DFND workers.
issue: https://git.uibcdf.org/MolI/topomt/issues/161
status: open
opened: 2026-12-02
closed:
severity: medium
verification: measured
area: [dfnd, performance]
guard:
normative:
blocked_by: []
supersedes: []
---

# Sharing strict edge and face results between workers

## What and why

In the two-process experiment, crambin repeated 121 support constructions
for 1,237 distinct supports. Lysozyme repeated 350 for 3,742. A persistent
pool reduced total latency by 17% and 16%, respectively. The cost of the
duplicated supports has yet to be timed. [Matched serial and parallel study](../archive/dfnd_support_acceleration.md#two-workers-on-one-frame)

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
