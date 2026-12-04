---
summary: Qualify the optional installed Rust backend for strict DFND on Linux and Python 3.14.
issue: https://git.uibcdf.org/MolI/topomt/issues/176
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance, packaging]
guard: tests/test_dfnd_native_backend.py::test_installed_rust_backend_preserves_strict_graph_and_dry_banks
normative:
blocked_by: []
supersedes: []
---

# Installed Rust clipping for strict DFND

`topomt-dfnd-rust` is a separately installable compiled wheel. Putting the
extension in the base wheel would make that wheel platform-specific and would
require revisiting the current Conda `noarch` delivery design. The companion
keeps the base wheel pure Python and supplies the optional exact clipping and
support kernel under a versioned ABI. It reuses the Rust crate already used by
BenchLab and uses setuptools-rust, following the local MolSysMT packaging
precedent. The Numba volume kernels remain work for their owning issue.
[#82](https://git.uibcdf.org/MolI/topomt/issues/82)
· [#45](https://git.uibcdf.org/MolI/topomt/issues/45)

## Runtime route

`available_dfnd_backends()` uses the installed module and checks its ABI. It
reports Python alone when the optional module is absent. The default Python
query works without the companion. An explicit Rust query requires
`shared_faces`. The companion import and the Rust atlas belong to that
execution path. Each query owns its atlas and, when requested, its bounded
worker pool. The Python and Rust routes share the strict graph assembly and
use the same scientific query settings and result identity.
[Public backend controls](../../docs/content/user/dfnd_geometry.md#rust-clipping-for-strict-queries)

The historical BenchLab adapter can still load its development binaries by
path. Its exact support conversions and within-frame schedule are shared with
the installed route. The installed route constructs its atlas directly and
loads the extension through the regular Python importer.

## Installed verification

The tested source is `e2b4899`. The base wheel was `py3-none-any` and the
companion wheel was `cp311-abi3-linux_x86_64`. The base build's generated
`topomt/_version.py` accounts for its local `.dirty` version suffix. The artifact
record gives the exact names, digests and embedded extension digest. The base
wheel imported and ran a strict Python query before the companion was installed.
An explicit Rust request then raised the expected dependency error. With both
wheels installed, `pip check` passed and Python loaded ABI 1 from the companion.

The receiver used an isolated virtual environment seeded with copies of the
runtime dependencies from the development environment. It reused the Conda
shared libraries for those dependencies. The final fixture pass included the
local OpenMM package for PDB bond inference. The Python path contained the
installed wheels and the copied comparison scripts, with no checkout paths.

| Installed control | Probe (Å) | Finite regions | Openings | Dry tetrahedra | Dry shared-face edges |
| --- | ---: | ---: | ---: | ---: | ---: |
| Regular tetrahedron | 1.4 | 1 | 0 | 0 | 0 |
| Separated gates | 1.4 | 2 | 2 | 0 | 0 |
| Parallel passages | 1.4 | 2 | 2 | 0 | 0 |
| Parallel passages | 20.0 | 0 | 0 | 28 | 44 |
| Crambin (1CRN) | 1.4 | 10 | 9 | 1,839 | 3,571 |
| Lysozyme (2LYZ) | 1.4 | 32 | 22 | 5,781 | 11,165 |

For every profile, Python and Rust with one and two workers produced identical
digests of the ordered substrate arrays, face diagnostics, full raw result,
promoted features and parent links, and dry banks. Both protein profiles also
matched all nine recorded fingerprints from the earlier serial-geometry study.
The record retains the actual Python-first timing sequence and peak RSS for
each process.
[Fixed-frame serial geometry record](../DFND/corrections/serial_geometry_2026_12_03.json)

The selected Python suite passed 177 tests with the companion installed on
the test import path. The Rust crate passed 13 unit tests and the Sphinx HTML
build passed with warnings treated as errors.

## Reproduce the comparison

Build the base wheel at the recorded source revision and the companion from
`devtools/benchlab/rust_clipping`. Install the wheels in a compatible environment
with the TopoMT runtime dependencies. In the qualification environment, the
receiver loaded only the staged runtime packages and the installed TopoMT
wheel. `rustc` and `cargo` were unavailable on its executable search path.

Run the comparison with copies of `devtools/benchlab` and
`devtools/reference_validator` on the import path and the receiver working
directory outside the source checkout. The module loads the built-in synthetic
fixtures and pinned PDBs from the installed package.

```bash
python -m devtools.benchlab.installed_native separated_gates
python -m devtools.benchlab.installed_native parallel_passages --probe 20
python -m devtools.benchlab.installed_native 1crn
python -m devtools.benchlab.installed_native 2lyz
```

[Artifact hashes and installed measurements](../DFND/corrections/installed_rust_backend_2026_12_03.json)

The wheel tag describes the extension ABI target. This receipt qualifies
Linux x86-64 with CPython 3.14 in the inspected runtime. Public delivery,
additional Python minors and other platforms retain their package and matrix
checks. [#74](https://git.uibcdf.org/MolI/topomt/issues/74)

## Automatic selection after the installed pilot

The qualified wheel above was tested with explicit backend selection. The
current strict query default is `backend='auto'`. It uses Rust when the
companion is available and Python when it is absent. Rust uses one worker by
default. An import failure in an installed extension propagates through
automatic selection. Explicit selection and worker limits remain available.
The BenchLab measurement tools select their comparison backends explicitly.
[Current user controls](../../docs/content/user/dfnd_geometry.md#rust-clipping-for-strict-queries)

The selection tests exercise the stock strict and raw entry points and
`at_probe` using the qualified companion. The selected suite passed 178
tests with the companion and 174 with four companion-only skips without it.
The legacy separated-gates benchmark also matched its Python and development
Rust results with the installed backend available.

## Native candidate selection after profiling

A stage profile on `1cb8423` split native support construction into finding
candidate atoms, pruning dominated candidates, clipping power cells and
assembling their free connectivity. Each instrumented query used one worker
and the same pinned protein cases and 1.4 Å probe as the installed pilot.

| System | Complete query | Find candidates | Prune candidates | Clip cells | Assemble connectivity |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1CRN | 2.65 s | 0.15 s | 0.03 s | 0.82 s | 0.06 s |
| 2LYZ | 8.77 s | 0.69 s | 0.11 s | 2.78 s | 0.18 s |

The lysozyme profile spent 1.46 s clipping faces and 1.24 s clipping
tetrahedra. For faces alone, 211,687 candidates became 25,535 retained
owners. A trial using Euclidean remainders to normalize rational points
increased query times on both structures. A separate trial that specialized
triangle corners and sides produced small gains in 2LYZ and overlapping
timings in 1CRN. Both trials preserved the saved fingerprints.

The adopted change keeps exact signed 128-bit values through candidate
selection and dominance pruning. It converts the retained owners to
arbitrary-precision values for clipping. Every subtraction, square and sum
in the fixed-width search checks for overflow. An out-of-range cutoff or a
candidate admitted by the cutoff whose powers or sum exceed the range triggers
the arbitrary-precision search. An overflowing site that fails all the original
corner cutoffs can still be discarded using exact arithmetic. The two paths share
the same ordering by power sum and site rank, the inclusive candidate cutoff
and strict dominance. If a covering ball was dominated, its dominator also
covers every corner, so the covering-ball shortcut can use the retained owners.

Four fresh processes per variant warmed up on `separated_gates`, then called
`get_topography` once per protein. The order was baseline, candidate,
candidate, baseline, then its reverse. One logical CPU and one numeric-library
thread were used throughout. The baseline and candidate shared the same
Python checkout and Rust release build settings.

| System | Baseline wall trials (s) | Candidate wall trials (s) | Median wall before → after | Median CPU before → after |
| --- | --- | --- | ---: | ---: |
| 1CRN | 2.557, 2.700, 2.546, 2.566 | 2.429, 2.533, 2.472, 2.348 | 2.561 → 2.451 s | 2.561 → 2.450 s |
| 2LYZ | 8.702, 8.629, 8.284, 8.198 | 8.156, 10.398, 8.011, 8.074 | 8.457 → 8.115 s | 8.456 → 8.114 s |

The slower 2LYZ wall trial used 8.524 s of process CPU time. Median wall
time fell by 4.3% and 4.0%, respectively. The measurements describe one
conformation per protein on the shared Linux host.

The focused native test exercises both representations on the same lattice,
including exact contact and overflowing corner powers. The saved fingerprints
cover the mesh and substrate, raw graph, public features and dry banks. They
matched on all timed protein trials. The 14 Rust and 59 selected Python tests
passed, including one- and two-worker comparisons of the native and Python
routes. All six tube profiles matched the archived wet and dry graphs and
public features. The independent witness check also passed for the 1.2 and
1.4 Å narrow-tube profiles before the replay reached its 90 s CPU limit.

The performance comparison uses the checkout and release-mode native binaries
staged in separate import paths. Wheel delivery and the full platform matrix
retain their separate qualification. [Forgejo #74](https://git.uibcdf.org/MolI/topomt/issues/74)
