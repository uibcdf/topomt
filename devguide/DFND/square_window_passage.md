# What grows when the end windows stay fixed?

**15 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180) ·
[BenchLab](../../docs/content/benchlab/synthetic/square_window_passage/index.md)
· [geometric protocol](../../docs/content/benchlab/synthetic/square_window_passage/protocol.md).**

## Decision for review

The first extra layer changes the native family. The fourth layer
blocks sideways escape at the midpoint. The sixth breaks a continuous
side opening into four windows. Only the seventh closes every side.
These are four different events on one fixed axial route. The earlier
[short entrance test](lattice_exposure.md#short-entrances-and-a-broad-interior)
covers a subset of the two cubic lattices. This isolated prism permits
a complete section-by-section argument.

Keep the component, all connected openings and their physical patches.
For the classification discussion, describe **intervals along a route**
with their lengths, lateral escape and the parts of the wall supporting
each conclusion. Retain lengths from each end and any interior breaks.
A single sum loses the position of the opening. The two four-layer
controls have the same total enclosed length and free volume. The
midpoint can reach a side at fixed height in only one of them.

| Control | Scope of the supported claim |
| --- | --- |
| [Regular and displaced lattices](lattice_exposure.md) | At least 0.85 Å of enclosed entrance on the 24 tested lines, followed by neighbor access and broad direct escape. |
| Square window, no added layer | About 1.461 Å of enclosure at each end, zero blocked boundary triangles and no dry bank. |
| Square window, full wall | All 15 Å enclosed laterally, two open ends and still no dry bank. The obstacles lie in partly free cells. |
| [Dense tube](../../docs/content/benchlab/synthetic/local_exits_and_walls.md) | A continuous interior barrier and a bent through-path. A straight free axis would be too restrictive. |
| [Surface groove](passage_banks.md) | Continuous upward access over the tested footprint. Wall area alone does not establish confinement. |

These measurements do not fix a universal length, a midpoint rule or a
requirement for perfect sealing. A general detector would have to handle
curvature, lateral branches and the choice of corridor independently of
the construction axes. Discuss the catalogue and public atom roles before
changing any promotion rule. The new unit makes no molecular or comparative
performance claim.

## Evidence and reproducibility

Commit `bfe30a9` fixes the coordinates, protocol and
[reference](../../devtools/benchlab/square_window_reference.py) before
native receiving. Preserve the original source IDs when a layer is absent.
The two four-layer controls permute identical gaps, so integrating any
quantity determined solely by the cross-section gives equal totals.
This is the basis for the volume equality. No volume quadrature was used.
The threshold at each open gap is bounded with 64 fractional bits in nm.
Four all-atom segments on either side of each transition check the bound.
The independently checked power cells recover one region per variant
and 29 connected openings across the nine queries.

Commit `de9ffba` adds the [native replay](../../devtools/benchlab/square_window_native.py).
The SciPy 1.18.1 mesh, strict shared faces, face-based dry grouping,
unfiltered query and one worker are common to the Python and Rust runs.
Each backend checks 250 local node witnesses and 100 hull patch witnesses
against the reference. Six anchors per query check the opposite direction.
The parent depth profile and registered children retain opening ownership.
Three physical openings in the first case have no child. The other 26
have one each.

At six added layers, the recorded cells with source IDs
`(24,25,27,33)` and `(24,26,27,34)` each have three local regions. The
checker clips to each tetrahedron while retaining all 32 atomic spheres.
Each of the three DFN witnesses lands in a distinct checked region.
All six nodes belong to the same global component. Cell identities and
graph hops describe this mesh. The replay checks every observed split
and the full hull independently. It does not re-enumerate every single-node
cell in isolation.

Run from the repository root in `MolI_dev@3.14`. Use a fresh private
scratch directory `T` and an available matching Rust companion for the
dual replay. The original companion was built offline with the locked
manifest in `devtools/benchlab/rust_clipping`, one Cargo job, release
profile, one codegen unit and `extension-module`. Run sequentially on
one CPU with single-threaded numerical libraries.

```bash
python -m devtools.benchlab.square_window_reference > "$T/reference_v1.json"
python -m devtools.benchlab.square_window_native "$T/dfnd_v1.json.gz"
python -m pytest --receptor=llm tests/test_square_window_passage.py tests/test_square_window_native.py
```

Compare the reference hashes and the native profiles separately from
the versioned scientific attribution. A changed triangulation requires
a fresh review of carrier counts and IDs. The two notebooks read saved
results independently and require no companion.

On Ixtlilton the nine references took 8.68 s and peaked at 23,824 KiB
RSS. Dual native receiving with witness checks took 26.80 s and peaked
at 157,164 KiB. These times include validation and startup. The 40
focused tests including the reader and reporting checks passed in
38.07 s. Both notebooks ran in fresh local kernels. Ruff, focused mypy
and the strict one-worker HTML build passed with the temporary
[documentation imports](documentation_checkpoint.md). All 465 pages
and 165,769 local links passed the site check. The five new downloads
and chart matched the sources byte for byte. Keep full-suite, package
and platform checks on the [normal checkpoint route](../forgejo_receiving_2026_11_20.md).
