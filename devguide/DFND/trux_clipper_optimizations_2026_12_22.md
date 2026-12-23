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

The exact index and linked normalization are available for receiver
testing in T-Rux's private `main` through
[T-Rux PR #12](https://git.uibcdf.org/MolI/trux/pulls/12).
The [published source replay](#replay-the-published-t-rux-source)
records the pinned revision. The most expensive measured phase
remains local DFND partitioning. The current triangulation outputs
already support the [production dry-face selection](#dry-face-selection-in-topomt)
with either provider.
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
Use `e104a0d0f15d312fad9299126c4896af4f6b7dba` for the full original
replay with both Python dry-face builders.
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

## Replay the published T-Rux source

The source for the two Rust primitives is
`0aedd05523335c363de59487d4071b73d0fd744c` on Forgejo.
Its [Rust API contract](https://git.uibcdf.org/MolI/trux/src/commit/0aedd05523335c363de59487d4071b73d0fd744c/devguide/exact_geometry.md)
defines closed queries, callback order, exact wide cases and handling
of zero denominators. The installed editable used for triangulation
and this source dependency have separate identities.

Use the [experimental build command](../../devtools/benchlab/rust_clipping/README.md#experimental-t-rux-clipper)
with a local T-Rux repository that contains this commit. The command
exports the Git object into scratch. It applies the archived receiver
adaptations to a copy of the standalone sources and builds offline
with a separate, locked dependency set. The experimental library and
`build.json` go into a fresh output directory. The receipt records the
T-Rux source SHA, input files, toolchain and resulting binary. The
standard crate and its lockfile support the regular standalone build.

Compare each new receipt with the corresponding `projective` arm
from the original run. Compare the complete normalized and exact
signatures, ordered dry rows, input hashes, query and tie policy.
Report the loaded Python triangulator and trial clipping-library
hashes separately.

TopoMT fetched this exact SHA in a clean temporary checkout. The
offline receiver build took 57.98 s on one CPU. Its native binary
SHA-256 was
`c30e54e42366f236cef67fa82ec19fda26ce48b1ce3e064ed37fe5f25a0e1157`.
The installed editable still reported
`ea659759ac95fde32b956ce48c384f601c42a87a848edbda86aaeca711cb5774`
as its triangulation binary. All five replays matched the original
TopoMT and the T-Rux supplier's receipts on the fields above.
The linked receiver's 16 Rust tests passed. These single runs verify
receiving the published source. The speed comparison remains the
paired panel above.

The supplier's receipts are in
`/fast_data_2/MolI/topomt/local_data/benchlab/trux-exact-geometry-0aedd05/`.
The [TopoMT replay receipt](../evidence/trux_clipper_published_0aedd05.json)
records both sources and binaries, observed phase timings and matched
fields. Its SHA-256 is
`103d86f6054ee8e4acc1ed7d1fdd77acae33410c0304957c0745be9a22375af3`.

## Dry-face selection in TopoMT

The normal dry-face builder now reads each interior face once from the
mesh's ordered source and destination tables. It selects pairs of dry
cells whose two face incidences are blocked. The row keeps both local
slots, the existing face ID and the existing source atom triple.
Face, edge and vertex connectivity policies share these face records.
Positive-area connectivity uses geometric contact polygons.

The [reciprocal-slot regression](../../tests/test_dfnd_wet_dry_adjacency.py)
derives the expected ordered rows directly from both providers'
neighbor tables. It also exercises a permeable incidence on each
side, a wet neighbor, and an empty dry set. The runtime uses the
already validated slots during a probe query.

| Case | Provider | Ordered dry-face rows | Previous builder (s) | Production builder (s) |
| --- | --- | ---: | ---: | ---: |
| 2PK4 | SciPy/Qhull | 8,056 | 0.089 | 0.0065 |
| 2PK4 | T-Rux | 8,056 | 0.096 | 0.0065 |
| 5CNA | SciPy/Qhull | 93,028 | 1.132 | 0.284 |
| 5CNA | T-Rux | 93,028 | 1.030 | 0.272 |

Each complete strict query used the standalone Rust clipper and a 1.4 Å
probe with one worker in `MolI_dev@3.14`. It reproduced the corresponding
archived substrate, exact raw DFND, public result, and ordered dry-face
digest on the same provider. The table reports the median of five
alternating calls to each builder on the captured dry and permeability
arrays. The baseline method was read from
`e94d10d9f550342b238e0412d08764ee9cf41497`. Each timed pair produced equal
ordered rows. These times describe dry-face enumeration. The complete
queries and validation work peaked at 1,493,596 KiB RSS.

Ninety-two focused Python tests passed, including topology, dry banks,
both mesh providers and serialized geometry. Repository-wide Ruff and
both offline development indexes passed. The focused mypy check reports
the same eight diagnostics on the candidate and baseline.
The [production verification receipt](../evidence/dfnd_dry_face_slots_2026_12_22.json)
retains all timings, matched fingerprints and input identities.
Its SHA-256 is
`04bea001eae55163f9ad9a510c2131e65e1d55720610e3ba86c6697ed224c5d7`.

## Locked experimental build with a fixed triangulator

The developer command publishes the library and receipt in the chosen
directory after the offline build succeeds. Its tests cover an output
inside a Git checkout, changes in
the provider worktree, a missing source pin, a failed build, and the
registry package versions shared with the standalone Cargo lock.

The timing comparison fixes the current SciPy/Qhull receiver, prepared
inputs and strict DFND query. It varies only the native clipping library.
For each molecular frame the first pair runs the standalone library and
then the experimental one. The second pair reverses the order. The
three probe radii of the tied fixture also run on both libraries with
SciPy/Qhull. Separate T-Rux triangulation runs check the experimental
library on the same molecular frames and tie fixture. All runs use one
pinned CPU and one worker in `MolI_dev@3.14`.

| Input | Clipping build | Mesh preparation (s) | Local partitions (s) | Strict query (s) | Public projection (s) | Total (s) | Peak through projection (MiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2PK4 | Standalone | 1.599 | 1.827 | 2.929 | 0.444 | 4.972 | 361.76 |
| 2PK4 | Experimental | 1.680 | 1.536 | 2.649 | 0.441 | 4.771 | 361.87 |
| 5CNA | Standalone | 9.527 | 33.339 | 47.079 | 3.487 | 60.093 | 1168.92 |
| 5CNA | Experimental | 9.517 | 25.723 | 39.130 | 3.416 | 52.063 | 1169.36 |

The two 5CNA pairs save 7.97 and 8.09 s in the complete query. The
median is 13.4% lower, with a difference of 0.44 MiB in peak RSS
through projection. The same measurement on 2PK4 saves 0.20 s by
the median. Local partitions account for most of the difference.

The independent native controls on the built artifact passed 144
rational cuts, 315 lower-power searches and 12 exact support
constructions, including the wide-coordinate and squared-radius
fallbacks. Fourteen focused Python tests, scoped mypy, Ruff and both
offline indexes passed.

All 19 runs reproduced the archived exact and normalized results
for their triangulator, including wet and dry graphs, ordered dry
rows, openings and public atom memberships. In the tied geometry,
both triangulators recovered passage at 1.0 Å and separation at
1.4 and 1.6 Å. The [build and replay receipt](../evidence/trux_exact_build_replay_2026_12_22.json)
retains the two binary identities, the phase timings and the matched
fields. Its SHA-256 is
`863605f43a250c8872cbba7fddedc273b776e69ed89bacb16806910283e08091`.
