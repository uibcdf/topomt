# Delimit a straight connector between two inferred junctions

21 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) ·
[BenchLab](../../docs/content/benchlab/synthetic/paired_channel_junctions/inferred_boundaries.md).

The [initial protocol](../../docs/content/benchlab/synthetic/paired_channel_junctions/inferred_boundaries_protocol.md)
held the construction labels and surfaces outside the predictor.
The first valid graph band assigns exterior mouths to each junction.
For each group, fit its two deepest wall-centered transect locations
at every exterior mouth, using the existing rational projector solve.
The fit and paths must remain in the parent and the fitted position
must lie on its assigned graph support. A connector requires the
straight segment between the fitted points to be strictly clear.
Use the fitted approach direction or connector secant to place one
cut per arm per junction.

For each candidate, block the selected connected patches together.
Check the complete resulting pieces and the direct incidence of
the blocked portals. The reference cuts come from the independently
analyzed vacancy labels and enter the shared arrangement only after
the candidate planes are frozen. The separate rational-sector
checker verifies all cuts. The measured reference pieces enclose
the same volumes as the original independently specified vacancy
parts. Stable original opening IDs align the inferred and reference
roles. For each role compare the intersection, missed and extra
volume using the same disjoint parts. The global role error sums
extra volumes once per assigned role.

The first replay found exact construction-center positions on both
geometries, four extra disconnected pieces at one probe radius and
the expected incidence at two probe radii. The latter gave a
connector volume of 0.627333 Å³, below the 2.289805 Å³ reference.
The [refinement protocol](../../docs/content/benchlab/synthetic/paired_channel_junctions/inferred_boundaries_refinement_protocol.md)
then inserted three equally spaced offsets between the existing two.
The first sampled offset satisfying the full incidence check was
`5r/4` in both systems, with `r = 0.9375 Å`. The paired connector
has 2.651632 Å³ and each fork has 3.707111 Å³ at this offset.
Retain the original failed cut and all four admitted scales.
The smallest passing sampled distance is a defined boundary
selection for these controls. No assumption of continuous
monotonicity or equal accuracy on new geometries is needed.

On the paired system, choosing the first admissible sampled offset
gives 1.102683 Å³ of differently assigned role volume, compared with
3.671294 Å³ for the best retained whole-region partition and
4.987414 Å³ at two probe radii. The four-way crossing gives
0.758055 Å³, compared with a 3.563484 Å³ minimum from whole-region
assignment. The two controls support assigning physical pieces
to a straight connector and its junctions at specified scales.
The remaining stage 5 side-arm work must establish roots and
cut supports when an arm has an interior end or returns to the
same channel. A curved connector is outside the tested scope.

## Replay

Use `MolI_dev@3.14`, SciPy/Qhull and one worker per process. The
runner rebuilds the two existing full-hull certificates in about
11 s each. Their canonical digests are
`201004945b95d3f17dbbb745048aee9e8f5b0aaca11bf4961826ea7fcd09afd6`
for the linked pair and
`33ee4afa136a5aa4e2704f8f0e202d36a3237ba06b2c1f4c58b36cbbf146aca3`
for the crossing. For repeated measurements pass an existing
verified certificate with `--certificate PATH`.

```bash
python -m devtools.benchlab.inferred_junction_boundaries paired_channel_junctions paired.json.gz --refine
python -m devtools.benchlab.inferred_junction_boundaries four_arm_crossing crossing.json.gz --refine
```

The refined panel gives identical archives through the Python and
Rust captures. Use `--backend rust` with the available clipping
companion. The companion SHA-256 in this run was
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
Replays with cached certificates take 21 s for the linked pair
and 16 s for the crossing, with peak RSS below 193,000 KiB on
Ixtlilton. The complete suite and platform matrix remain with
the regular validation checkpoint.

| Replay | SHA-256 |
| --- | --- |
| [Paired junctions](../../docs/content/benchlab/synthetic/paired_channel_junctions/inferred_boundaries_v1.json.gz) | `d6fcebbfc8b915037064cb5bc515890d049c370ee5f8d468e73d7427c6e70608` |
| [Four-arm crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/inferred_boundaries_v1.json.gz) | `a2ab6e5f1e4b71cb734ce1db940dd5779c5e337cfcb827cbf71ec0352063161b` |
