---
summary: Recognize strict zero-volume neighbors while preserving dry banks and mesh incidence.
issue: https://git.uibcdf.org/MolI/topomt/issues/159
status: resolved
opened: 2026-12-02
closed: 2026-12-02
severity: medium
verification: reproduced
area: [dfnd, api]
guard: tests/test_dfnd_shared_faces.py::test_strict_dry_graph_keeps_solid_cells_and_their_shared_faces
normative:
blocked_by: []
supersedes: []
---

# Strict component-side neighbors at a flat mesh row

The selector now recognizes `flat` as a known role outside both component
sides. The two frozen controls preserve ordinary mesh adjacency and select
the dry or wet volume-carrying neighbors as requested.

## What

Filtering the face neighbors of a tetrahedron by component side raised a
missing-context error when a neighbor had the recorded strict transit role
`flat`.

## How

The 20 Å `parallel_passages` control has 28 full-dimensional dry tetrahedra
and three exactly flat mesh rows. Neighbor filtering failed after bank
membership, atom support and shared-face edges had all been verified.

## Why

Traversal of the dry graph is needed for exposure, depth and future surface
relief studies. The recorded flat role is a complete answer about membership.

## What was refuted

The cells and their bank edges were present. The exception arose in the
public selector's interpretation of an existing role.

## Scope and exclusions

Keep flat rows in unfiltered geometric adjacency. Select bank members or wet
carriers when a component side is requested. Preserve the diagnostic for
missing role information in legacy data.

## Acceptance criteria

Check every neighboring cell against the known nonflat membership on the 20 Å
dry control and on the 1.4 Å wet control. Verify dry atom quadruplets, edges
and exposure. Keep the original residence-selector and missing-context guards.
