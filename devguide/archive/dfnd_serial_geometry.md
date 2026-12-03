---
summary: Batch mesh diagnostics and avoid clearance evaluation for excluded residence candidates.
issue: https://git.uibcdf.org/MolI/topomt/issues/169
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_delaunay_mesh.py::test_batched_mesh_diagnostics_match_scalar_at_singular_and_oblique_cells
normative:
blocked_by: []
supersedes: []
---

# Reducing serial geometry work per DFND frame

The [changing-frame benchmark](dfnd_changing_frames.md) identified serial
geometry as a significant part of the Rust pilot. Mesh construction also
computes volumes, edge extrema, condition numbers and circumspheres for every
tetrahedron. The former diagnostic code made separate NumPy calls per row.

The current code evaluates these diagnostics in bounded batches. The
circumsphere calculation keeps the original linear system and reduction for
three-component vectors. If a solve encounters a singular row, only that
batch retries its rows individually. The singular-row output remains its
centroid and zero radius. Shared volume, edge and condition helpers also serve
the weighted mesh. The volume calculation keeps the original homogeneous
determinant, including its binary64 behavior for translated coordinates.

The residence solver previously calculated four atom distances for each
generated center before discarding candidates outside a tetrahedron. The same
barycentric test now selects which centers reach the distance evaluation.
The code scatters clearances into their original candidate positions so tie
order, chosen center, candidate kind and four-site Apollonius diagnostics keep
their original contract. A dry cell still contributes its local diagnostics and
its complete mesh incidence. [Residence terminology](../../docs/content/dfnd/local_capacities.md)

## Measurements

The [measurement record](../DFND/corrections/serial_geometry_2026_12_03.json)
compares changes against `1cca7df` in the same environment. Summing the
medians for the four standalone mesh diagnostics gives 0.205 → 0.008 s on
1CRN and 0.672 → 0.028 s on 2LYZ. A trial using an `einsum` reduction was
marginally faster but changed binary64 values. The chosen dot contraction
agreed with the original on proteins, tubes, and translated and nearly
degenerate inputs, including singular-row recovery.

| Protein | Generated and admitted centers | Complete residence pass, before → after |
| --- | ---: | ---: |
| 1CRN | 281,444 → 35,471 | 0.231 → 0.115 s |
| 2LYZ | 918,172 → 121,989 | 0.686 → 0.356 s |

On the complete fixed-frame Python query, the median repeated call went from
4.68 to 4.35 s on 1CRN and from 16.09 to 15.25 s on 2LYZ. Peak process RSS went
from 414 to 348 MiB and from 711 to 493 MiB, respectively. The fresh native
processes showed more wall-time variation, retained as individual trials.
In a separate one-worker 2LYZ comparison on one process with alternating
geometry implementations, the median complete query was 9.24 → 8.21 s and
mesh diagnostics including triangulation took 0.79 → 0.08 s.

Across seven changing 1CRN frames, the full-receiving median with the
two-worker Rust context was 2.09 → 1.74 s in a fresh process per version. The
reference sequence uses deterministic perturbations. The later
[OpenMM control](dfnd_openmm_protein_reporter.md) measures actual synchronous
integration separately.

The eight-frame sequence and the two fixed proteins reproduce the previous
public, raw, substrate and dry-bank fingerprints. The six tube replays also
match their archived wet and dry results. Independent mathematical reference
replay also matched the 183 catalog profiles and the two regions and two
openings of the separated-gates control. The selected local regression
selection passed 147 tests, including the frozen geometry and weighted mesh.

## Effect of the dry-cell filter

Of the cells certified covered by expanded balls, 807 of 1,277 in 1CRN and
2,653 of 3,913 in 2LYZ retain a positive bare residence radius. Also, 957 and
3,011 of those cells, respectively, have at least one positive local gate.
The expanded-ball certificate therefore cannot substitute for those measured
diagnostics in the complete current query. The earlier-filter proposal is
tracked under [Forgejo #158](https://git.uibcdf.org/MolI/topomt/issues/158).

## Replay

```bash
python -m devtools.benchlab.frame_preparation 2lyz --repeats 2 --check
python -m devtools.benchlab.frame_preparation 2lyz --repeats 2 --check --rust-library "$dfn_clip"
python -m devtools.benchlab.trajectory_frames --check devguide/DFND/corrections/changing_frames_2026_12_03.json --rust-library "$dfn_clip" --workers 2
python -m devtools.benchlab.tube_shared_faces --check-record
python -m pytest tests/test_delaunay_mesh.py tests/test_weighted_delaunay_mesh.py tests/test_dfnd_geometry_primitives.py
```
