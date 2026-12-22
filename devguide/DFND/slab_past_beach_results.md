# Full dry-volume bounds from two route windows

21 December 2026 · [TopoMT #180](https://git.uibcdf.org/MolI/topomt/issues/180)
· [Frozen protocol](slab_past_beach_protocol.md), commit `89778b07`
· [BenchLab](../../docs/content/benchlab/synthetic/local_exits_and_walls.md#how-much-dry-volume-can-the-probe-sweep)

The connected piece of the window supplies the probe centers. The target
is the complete dry partition of the original hull. All 402 tube cells
and all 184 crossing cells contribute a row, including cells outside the
window and cells without a shore on the parent. One union per target
combines all eligible clipped source cells. Disjoint dry interiors permit
addition across target cells. The integration and archived placement
proofs contribute the larger of their lower bounds in each cell.

| Measurement | Confined tube | Exposed crossing |
| --- | ---: | ---: |
| Total swept dry volume, Å³ | [6.6278, 7.3507] | [0.06625, 0.12115] |
| Volume in cells with a parent shore, Å³ | [6.6253, 7.3454] | [0.06520, 0.11884] |
| Volume in cells without a parent shore, Å³ | [0.002452, 0.005377] | [0.001048, 0.002317] |
| Reached dry cells | 14 | 15 |
| Reached cells without a parent shore | 1 | 2 |
| Excluded dry cells | 388 | 169 |
| Undecided cell reach | 0 | 0 |

Table endpoints are rounded outward. Tube cell 403 and crossing cells
45 and 103 have no original shore on the selected parent. The archive
contains a strictly free center in the selected window and a tetrahedron
inside each of those cells and the corresponding probe ball. All thirteen
prior dry-cell certificates per case remain compatible with the new bounds.
The reported interval is for the entire union at the given probe and
window scale, including overlapping placements.

## Refinement and reproducibility

The pilot used target depth 6, source depth 1 and at most 16 refinements.
It returned intervals of [4.3436, 8.5953] Å³ in the tube and
[0.00358, 0.29603] Å³ in the crossing. At depths 9 and 2 with a budget of
38 the intervals narrowed to [6.3559, 7.4954] and [0.04321, 0.13542] Å³.
The final replay uses target depth 10, source depth 3 and at most 52
refinements. The two successive comparisons intersect in every dry cell.
The total widths are 0.723 and 0.0549 Å³. The passage-study policy asked
for widths of about 0.663 and 0.00663 Å³. Both aggregate precision entries
remain unresolved at this budget. Every cell has a reach decision.

```bash
python -m devtools.benchlab.slab_past_beach "$scratch/sweep-python.json.gz" \
    --backend python --depth 10 --source-depth 3 --max-steps 52
python -m devtools.benchlab.slab_past_beach "$scratch/sweep-rust.json.gz" \
    --backend rust --depth 10 --source-depth 3 --max-steps 52
cmp "$scratch/sweep-python.json.gz" "$scratch/sweep-rust.json.gz"
```

On Ixtlilton, `MolI_dev@3.14` ran the final comparisons with one CPU
and one numerical thread per backend. Python took 115.26 s and
322,832 KiB peak RSS. Rust took 115.14 s and 327,820 KiB peak RSS.
The isolated clipping binary had SHA-256
`9b250c00b309b999c4c84cae6e409c9fcfd4875c00614ff8859fcc54676f1069`.
The [archive](../../docs/content/benchlab/synthetic/artifacts/local_exits_v1/slab_past_beach_v1.json.gz)
was identical byte for byte across backends and has SHA-256
`2b8d735bf7c7379f8bff5f1320630050a330270ab295144a26140834f80fcc59`.
The focused sweep, section and reporting run passed 58 tests.
Ruff, targeted mypy and the report indexes passed.
A broader run including the expensive whole-passage fixtures reached the
145 s time limit. The focused run excludes seven legacy frozen or refined
fixtures. The previous route-window body archive reproduced byte for byte
after sharing the source-window reader.

The serial Sphinx build at `3e08740d` passed with warnings treated as
errors and the local documentation extensions supplied by `topomt-dev`.
Site verification covered 549 pages and 240,270 local links. The generated
download matched the checked-in archive.
