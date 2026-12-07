---
summary: Identify common atom-pair supports of wet components and determine which parts of each edge the probe can reach.
issue: https://git.uibcdf.org/MolI/topomt/issues/181
status: open
opened: 2026-12-06
closed:
severity: medium
verification: inspected
area: [dfnd, benchlab]
guard:
normative:
blocked_by: []
supersedes: []
---

# Record shared Delaunay edges between distinct wet components

## What

Two disconnected wet components can occupy tetrahedra incident to the same
atom pair. Record that incidence at a fixed frame and probe radius, with the
original source atoms and the regions on each side.

## How

Parameterize the atom-pair segment, intersect it with all probe-expanded atom
balls and map the remaining intervals to the incident regions. Keep excluded
threshold contacts and uncertain interval ownership explicit.
[Development plan](../DFND/feature_and_motif_development_plan.md#shared-delaunay-edges-of-distinct-wet-components)

## Why

In `separated_gates`, PDB atoms 1 and 2 are 4 Å apart and each has radius 1.70
Å. Clearance anywhere on their edge is at most 0.30 Å. The two gate regions
are separate at 1.4 Å and connected by a detour at 1.0 Å.
[Six-atom geometry and barrier](../../docs/content/benchlab/synthetic/separated_gates/system.ipynb)

## What was refuted

The six-atom detour establishes that a merge can occur while the common edge
stays completely covered.

## Scope and exclusions

The result is a spatial relation on a given mesh. Traversal and the dry and
wet graphs retain their independently checked incidence.

## Acceptance criteria

- Recover the same atom pair at both probes, two distinct component owners at
  1.4 Å and their common owner at 1.0 Å. Verify the detour independently.
- Exercise a shared vertex only, disjoint reachable intervals and strict
  threshold contact. Retain all owners and a witness or an unresolved interval
  for every asserted relation.
