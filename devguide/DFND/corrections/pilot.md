# Reading and replaying the tetrahedron catalog

The [SQLite catalog](tetrahedra.sqlite3) holds **183 tetrahedron/probe profiles**.
Its source baseline is TopoMT `819ed9a91b42deb5ff3ed0054e84c2d59d04326c`.
One row of `cell` describes one tetrahedron at one probe with one radius
assignment. It includes the input model, six edge interval counts, four
face-patch counts, complete 3D reference count and both separator lower
bounds. The [replay program](replay.py) reconstructs it from the packaged
PDBs and the analytic and seeded inputs.

| Cohort | Profiles | Empty / one / two / six regions | Reference splits | Pair rule detects | Pair and vertex rules detect |
| --- | ---: | --- | ---: | ---: | ---: |
| BenchLab and analytic controls | 83 | 1 / 60 / 20 / 2 | 22 | 14 | 22 |
| Mixed-radius holdout, seed 320516 | 100 | 6 / 84 / 10 / 0 | 10 | 4 | 5 |

The combined lower bound equals the reference count in all 83 BenchLab
profiles and 93 of the 100 holdout profiles. The seven disagreements are five
missed splits and two resident tetrahedra where the sampler found no free
position. Establishing completeness needs a separate connectivity proof.
The [validation plan](validation.md) names those cases.

The first cohort comprises 4 and 28 solid tetrahedra from the 6- and
16-carbon PDBs at two probes each, the regular tetrahedron at three probes,
and four isolated controls at two probes and two radius assignments. The
16-carbon mesh also emits three exactly flat rows at each probe. The seeded
cohort draws noncoplanar integer coordinates in Å, permutes the four radii
of C, N, O and S (1.70, 1.55, 1.52, 1.80 Å), and draws a 1.0, 1.4 or
1.8 Å probe. These frequencies describe the sampled synthetic inputs.

## How to interpret a row

- `model_nm` records all atomic centers and radii, probe, domain, source and
  contact convention. Numerator/denominator strings encode the exact values
  in nm. For the PDB cases these preserve the binary64 values received by
  DFND. The isolated controls use exact decimal rationals.
  `probe_angstrom` is the human-readable query value.
- `n_regions` and `region.representative_nm` come from the checked all-atom
  3D power-cell topology. Restricting its checked graph to each individual
  triangle and edge yields `piece`, `edge_to_face` and the `face_to_region`
  view. One face can have several patch rows. A face with zero patches has
  an explicit zero in `face_or_edge`. A region with no exits still has a
  `region` row. IDs are local to the profile and each patch number to its face.
- `cut` retains pair candidates including unsuccessful ones, with the tested
  fraction of the opposite edge. `separator` contains all fully covered
  triangular sections, including the single-atom cases. `region.side_vector`
  gives the side of each oriented section in `separator.ordinal` order.
  The finite witness search gives `pair_lower_bound` and
  `separator_lower_bound`. A lower bound of one establishes at least one
  free region. Only the complete reference determines whether there are more.
- `count_rule` names the separate BenchLab exact-count route checked against
  `n_regions`. Every physical obstacle and the semantics of the
  [clipped power-cell reference](../reference_validator_power_cell_construction.md)
  remain part of the comparison. The rules for constructing the cuts are
  described in the [checkpoint](README.md).

## Queries to resume the investigation

From the checkout root, open the catalog with the development Python 3.14
SQLite shell. The following queries only read the file.

```bash
python -m sqlite3 devguide/DFND/corrections/tetrahedra.sqlite3
```

Inspect the two exits that share each lateral face of B.

```sql
SELECT face, patch, region_id
FROM face_to_region
WHERE system = 'separated_gates' AND tetrahedron = '1-2-3-5'
  AND probe_angstrom = 1.4
ORDER BY face, patch;
```

Find the five missed splits. Four already have distinct side vectors for
their two reference regions. In `holdout_023` the two vectors are empty.

```sql
SELECT c.system, c.probe_angstrom, c.n_regions, c.separator_lower_bound,
       count(DISTINCT r.side_vector) AS distinct_reference_vectors
FROM cohorts c JOIN region r ON r.cell_id = c.id
WHERE c.cohort = 'holdout' AND c.n_regions > 1 AND c.separator_lower_bound < 2
GROUP BY c.id ORDER BY c.system;
```

Recover the obstacles and the domain of the first two experiments. The
`face_to_region` view used for B also accepts either holdout system name.

```sql
SELECT system, probe_angstrom, vertices, model_nm
FROM cell WHERE system IN ('holdout_001', 'holdout_023') ORDER BY system;
```

## Rebuild from the checkout

Use the repository's `MolI_dev@3.14` environment from the checkout root.
The metadata, reference labels and example queries can also be read directly
with SQLite. The [Forgejo receiving notes](../../forgejo_receiving_2026_11_20.md)
describe the project environment.
The program computes fresh reference labels and compares the set of patch
representatives on each shared face as seen from its incident tetrahedra.
It writes a new file after the geometric and database checks.

```bash
scratch=$(mktemp -d)
python -m devguide.DFND.corrections.replay "$scratch/tetrahedra.sqlite3"
sha256sum devguide/DFND/corrections/tetrahedra.sqlite3 "$scratch/tetrahedra.sqlite3"
```

In a clean checkout of `bb6383c6f5ceaf0412791f9c4d385e7125c72611`, Python
3.14.10 and SQLite 3.54.1 rebuilt the catalog byte for byte. Its SHA-256 is
`ac3eb94420923a97151bbd5a21b8537bd173adc90234e03781d103a8dcb0fdfc`.
The three queries above returned six face-patch rows, five missed splits and
two input models from both copies. Both passed SQLite integrity and
foreign-key checks. The physical checks use counts, patch membership and
verified witnesses. [Next experiments and acceptance criteria](validation.md)

The [figure source](plot_sections.py) draws the two analytic sections in
the checkpoint from their coordinates in Å. To render a fresh copy in the
same scratch directory, run
`python -m devguide.DFND.corrections.plot_sections "$scratch/sections.png"`.
The clean checkout also reproduced the PNG byte for byte. All 51 tests passed
across the four BenchLab modules listed in the validation plan and the
reporting-protocol and comparative-findings test modules.
