---
summary: Align DFND edge atom pairs and lengths with first-appearance IDs.
issue: https://git.uibcdf.org/MolI/topomt/issues/197
status: resolved
opened: 2026-12-15
closed: 2026-12-15
severity: medium
verification: measured
area: [dfnd]
guard: tests/test_dfnd_graph_contract.py::test_mesh_edge_id_preserves_atom_pair_and_incidence
normative:
blocked_by: []
supersedes: []
---

# Edge incidence and atom identity

## What

At `47a8fdc` the atoms and length of a mesh edge could describe a
different edge from the incident tetrahedra in the same record.
The discrepancy was found on the native SciPy path while reviewing
TetraRex's output conventions. TetraRex did not participate in these
DFND queries.

## How

Run the synthetic PDBs through `get_topography` with a 1.4 Å probe,
`shared_faces`, `positive_area` and one Python worker. Enumerate the
six unordered atom pairs of each tetrahedron. In `separated_gates`
the third first-appearance pair was (0, 4), incident on rows 0 and 2.
Its record held (0, 3), whose incident rows were 1 and 3. All indices
here are zero-based except the edge ID. These row numbers are examples
on one triangulation. Compare by support on other builds.

## Why

The graph computed IDs by first appearance and indexed a lexicographically
ordered table of unique pairs with those IDs. An atom or length selection
could therefore report the wrong incident cells. Two pairs may have the
same incidence, so checking incidence alone can miss a permutation.

## What was refuted

The single regular tetrahedron passed because its edges already appear
in sorted order. The dry edge grouping uses the ID buckets directly.
The dry sweep studies use tetrahedral coordinates and verified positions.

## Scope and exclusions

The defect concerns mesh edge metadata. Gate values, transit decisions,
the physical model and catalogue policy are outside the change. Keep
frozen observations. Regenerate edge records from the original mesh and
atom mapping before using historical lengths or selections.

## Acceptance criteria

Check the ID against the first appearance of every local pair, its
original source atoms, length, selector and complete incident set for
both connectivity policies. Verify unchanged IDs and component partitions
on the four reproductions.

## Resolution

Index the unique pair table by the first-appearance permutation before
freezing the mesh. Preserve every tetrahedron's six IDs. The regression
first failed for both policies on pair (0, 3) versus (0, 4), then passed
with a nonmonotonic source map. It also exercises the combined atom and
tetrahedron filters of `select_edges`.

| Synthetic PDB | Edges | Wrong ID to pair before | Wrong incidence before | Wrong after either check |
| --- | ---: | ---: | ---: | ---: |
| regular_tetrahedron | 6 | 0 | 0 | 0 |
| separated_gates | 13 | 11 | 10 | 0 |
| straight_tube_narrow_dense | 548 | 548 | 548 | 0 |
| surface_groove | 1346 | 1346 | 1346 | 0 |

Checked all 1913 records against independently enumerated pairs and
coordinate lengths. Per-case SHA-256 digests of the JSON serialization
of the edge ID matrix, neighbor matrix, strict region graph, wet records,
dry interfaces and dry bank member lists matched across the correction.
The [reader guidance](../../docs/content/dfnd/results_and_provenance.md#reading-a-mesh-edge)
describes earlier results. To recover an existing mesh, traverse its
rows in order, sort the four local indices, then enumerate pairs in
lexicographic order. Give each previously unseen pair the next ID.
Map back to the saved source atoms and compute distance in nm. A new
triangulation may choose different rows or diagonals.

## Verification scope

Both regression variants passed on the Python source checkout.
The reporting and comparative indexes passed their offline checks.
Sphinx built the public documentation with warnings treated as errors
and notebooks off. The build used the active TopoMT and MolSysMT clones
and only missing documentation packages from `topomt-dev`.
Bounded mypy with untyped bodies checked reported the same diagnostics
as at `47a8fdc` after removing line numbers, 18 in the graph module
and 10 in its contract tests. The
[typing work](../pending_bugs/native_dfnd_typing.md) remains open.
Full suite, installation, platform and release checks remain with the
[regular qualification checkpoint](../forgejo_receiving_2026_11_20.md).
