# Receiving three strict DFND optimizations

22 December 2026 · [TopoMT #198](https://git.uibcdf.org/MolI/topomt/issues/198) ·
[T-Rux #10](https://git.uibcdf.org/MolI/trux/issues/10) ·
[T-Rux #11](https://git.uibcdf.org/MolI/trux/issues/11)

The [previous receiver profile](trux_current_clipper_replay_2026_12_22.md)
put most of the cost in strict local partitions. This replay changes one
operation at a time on the same received mesh.

| Arm | Change relative to the preceding arm |
| --- | --- |
| Baseline | Current TopoMT clipping companion and dry-face row builder |
| Index | Exact lattice search for the lower-power box and the union of owner balls |
| Normalization | T-Rux homogeneous normalization called from the index-enabled clipper |
| Reciprocal slots | Select eligible dry faces with the receiver's existing neighbor slots before constructing the ordered rows |

The Rust range query supplies candidates. The cutoff at a support corner
plus the largest site weight bounds the squared distance of any eligible
site from that corner. TopoMT still applies the exact power inequalities,
preserves original candidate ranking and uses arbitrary-precision arithmetic
when the ranges exceed the checked integer widths. The normalization
primitive reduces homogeneous integer coordinates without rounding.
Reciprocal-slot selection uses the existing row and face order and checks
permeability in both directions. It exercises `dry_adjacency='face'`.
The positive-area dry-contact construction has its own path.

## Complete query on 5CNA

Each value is a median of two complete observations. Triangulation and
table validation are included in the total. The dry-face row clock is
part of the strict query alongside local partitions and graph assembly.

| T-Rux arm | Triangulation (s) | Validate tables (s) | Local partitions (s) | Wet assembly (s) | Dry-face rows (s) | Public projection (s) | Total (s) | Peak through projection (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Baseline | 0.603 | 0.135 | 30.709 | 2.152 | 0.919 | 3.458 | 57.443 | 1180.7 |
| Index | 0.575 | 0.124 | 27.504 | 2.089 | 1.060 | 3.597 | 54.893 | 1181.2 |
| Normalization | 0.644 | 0.145 | 23.547 | 2.095 | 0.928 | 3.466 | 49.853 | 1181.2 |
| Reciprocal slots | 0.581 | 0.135 | 23.535 | 2.128 | 0.118 | 3.351 | 49.017 | 1182.9 |

The combined median is 14.7% lower. Most of the saving is in local
partitions. The dry-face step retained the same 93,028 rows in the same
order and saved about 0.81 s in its own clock. Its two whole-query
differences ran from 0.02 s slower to 1.69 s faster on this host.
All four arms had identical ordered substrate, raw DFND, dry-bank and
public fingerprints. Peak RSS through projection varied by about 2.3 MiB.

## Complete query on 2PK4

| T-Rux arm | Local partitions (s) | Dry-face rows (s) | Total (s) | Peak through projection (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 1.683 | 0.078 | 4.767 | 362.2 |
| Index | 1.708 | 0.085 | 4.871 | 362.5 |
| Normalization | 1.488 | 0.082 | 4.666 | 362.4 |
| Reciprocal slots | 1.366 | 0.008 | 4.344 | 363.6 |

The index-only whole-query timings straddled their paired baselines.
The complete variant saved about 0.42 s by the median. The staged runs
retained all 8,056 ordered dry-face rows and identical raw and public
fingerprints across all arms. The full-query median mixes variation in
the partition and projection phases with the small isolated dry saving.

## SciPy/Qhull and the case with ties

The 14 normalized signatures agree between SciPy/Qhull and every
T-Rux arm on both proteins. They cover the mesh and edge incidence,
components, wet patches and seams, opening ownership, ordered source
membership after canonicalization and public descriptors at the
recorded comparison precision. On the SciPy mesh the reciprocal-slot
builder returned the same ordered records and the full raw result
matched. The isolated 5CNA row-builder clock went from 0.969 to 0.122 s
with SciPy in one pair.

For `separated_gates`, both triangulators and all four T-Rux arms
recover one percolating feature at 1.0 Å and two pockets with two
mouths at 1.4 and 1.6 Å. The anchor points are connected at the
smallest radius and separate at the other two. These observations
match the independent case reference and the 14 normalized
signatures agree at each radius.

## Receiving decision

Prioritize the linked normalization and exact index for a published,
pinnable Rust revision under T-Rux #10 and #11. The most expensive measured
phase remains local DFND partitioning. The current triangulation outputs
already support the dry-face change with either provider. That change
can be reviewed in TopoMT as a separate patch using the ordered row
digest and both reciprocal-slot comparisons as guards.
SciPy/Qhull remains the operational reference and default. This
delivery qualifies the three experiments on the declared panel.

## Exact controls

The shared index control reproduced 111 ordered lower-power results
from independent integer evaluation and 12 exact synthetic supports.
A separate 45-site control used unequal weights and an unsorted site
order. All three libraries matched 400 independent lower-power queries
and the complete geometry and witnesses of 16 selected supports.
Its transformations included a scale of `2**70` and offsets both
within and beyond the machine coordinate width. In the shared rational
clip control, the three libraries passed all 432 checks of canonical
coordinates against independent fractions, including exact endpoint
contacts and denominators over one thousand bits.

Thirty focused Python tests and 49 Rust library tests passed. Ruff,
focused mypy with untyped SciPy and T-Rux imports, and both offline
report index checks passed. The complete trial processes, including
fingerprinting, reached at most 1,490,812 KiB RSS. Ixtlilton retained
more than 52 GiB of available physical RAM with zero swap use at
the sampled boundaries. The working copies, binaries and caches
are regenerable and the [35 observation receipts](../evidence/trux_clipper_optimizations_2026_12_22.json)
are the retained record. Their SHA-256 is
`ce64bb2fd11763826bc87457fa4d936899c3ad1bdf926375aa79ca13d6853736`.

## Reproduce the replay

Run in `MolI_dev@3.14` from the TopoMT checkout. The production sources
measured here are at `9197ea1796cfa63f04e09aaf3b86502d3d076fd7`.
The T-Rux source checkout was `5c0923603fb5a65ac52ec286c014c2513eebf5ec`
with the local lattice module. The editable's actual triangulator was
version `0.1.0` with native SHA-256
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`.
The identical editable was used in all T-Rux arms. The normalization
implementation was linked into a scratch clipper from a separate T-Rux
source copy. It did not come from the editable's compiled triangulator.

Follow the two `REPLAY.md` files under
`/fast_data_2/MolI/topomt/local_data/benchlab/` in
`trux-lattice-index-2026-12-22/` and `trux-projective-2026-12-22/`.
Keep the current standalone companion as `base` and apply
`receiver.patch` for `index`. For `projective`, apply the same index patch,
then `provider.patch` to the scratch T-Rux dependency and
`receiver-provider.patch` to the receiver. The run uses the linked
provider variant of normalization. Build offline in release mode on one
core with `extension-module,abi3-py311` and preserve each library.

| Build input | SHA-256 |
| --- | --- |
| T-Rux `src/lattice_index.rs` | `8d79cddcde5e609ef403ddf10a996c070dcf481496b6958b94c97dfc33fd954d` |
| Index `receiver.patch` | `d6b16531a7e03c296f31ca412f7b0d969eb6b14cf6c42b31150b584990390789` |
| Normalization `provider.patch` | `45c644a9d98171de5f07a5534043b09a869a316e110cf1835de55ad4e3622c31` |
| Normalization `receiver-provider.patch` | `1f0eda60ac6478aef5b4deae5a87e3984a56d88555fe3743b9067845fdff99f5` |

Use one pinned CPU, one numerical thread, and one DFND worker. Time each
sample in a fresh process, with a common task-local Numba cache primed by
the six-site smoke test. For each molecular frame run baseline, index,
normalization, reciprocal slots, then reverse the order. The two SciPy
checks use the baseline library with the original and reciprocal-slot
dry builders. The CLI checks the original PDB hash before preparing
coordinates and radii. It fingerprints exact ordered results after the
timed phases, records peak RSS up to public projection, and keeps an
ordered digest of every dry-face row before component assembly.

```bash
python -m devtools.benchlab.trux_clipper_replay 5cna trux /scratch/base/lib_dfn_clip.so base.json
python -m devtools.benchlab.trux_clipper_replay 5cna trux /scratch/index/lib_dfn_clip.so index.json
python -m devtools.benchlab.trux_clipper_replay 5cna trux /scratch/projective/lib_dfn_clip.so projected.json
python -m devtools.benchlab.trux_clipper_replay 5cna trux /scratch/projective/lib_dfn_clip.so slots.json --reciprocal
python -m devtools.benchlab.trux_clipper_replay 5cna scipy /scratch/base/lib_dfn_clip.so scipy.json
```

Repeat for `2pk4`. For `separated_gates`, run at `--probe 0.10`, `0.14`,
and `0.16` nm and compare the two fixed anchor points against the
[independent case reference](../../docs/content/benchlab/synthetic/separated_gates/index.md).
The synthetic T-Rux runs explicitly select symbolic ties.
