# Independent replay of the reference geometry

**14 December 2026 · [Forgejo #41](https://git.uibcdf.org/MolI/topomt/issues/41).**
The [reader design](../../DFND/reference_validator_exact_geometry.md)
gives the proof obligations and fallback. The [record](replay.json)
contains the input identity, scientific result digest, status, component
count, signed piece count where applicable, phases, CPU and peak RSS for
each read. It binds the checker sources and the replay script by SHA-256.

## What was compared

Read one saved model, certificate and expected result in a fresh Linux
process. Check their individual hashes against the frozen protocol before
parsing. Require acceptance and compare the canonical SHA-256 of the
entire verification record excluding only `python_version` and
`verifier_files_sha256`. This includes any unresolved precision flags,
endpoints and topology fields. The old and new readers also agree on
the model digest for the paired well.

The [analytic panel](../reference_validator_analytic_panel_v1/plan.json)
and [two deeper wells](../reference_validator_larger_systems_v1/plan.json)
use their tracked receiving archives. The island uses the original
study in `/fast_data_2/MolI/topomt/local_data/benchlab/closure-passage-island-controls-2026-12-05`,
with `SHA256SUMS` digest
`8ffea7dc20eb794a5f50c76409df1d707ef2555baba3fa7c9a0f34ef5f1a1a6e`.
The two island reads explicitly allow 244 triangular facets. Their
certificates check connectivity only. They cannot establish the precision
of an integral, the position of a centroid or the shape of the free space.

## Results for reader `88c95fa`

All 48 reads matched. All 46 volume requests retained resolved precision.
The following times are sums over individual reads. Memory is the maximum
for one read in each group.

| Inputs | Matching | Elapsed (s) | CPU (s) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Original profiles | 19/19 | 662.45 | 651.75 | 46.25 |
| Analytic controls | 25/25 | 1.62 | 1.58 | 28.18 |
| Wells | 2/2 | 45.71 | 45.51 | 43.17 |
| Island topology | 2/2 | 13.28 | 13.25 | 34.88 |

Each tube retained one free component on its first two profiles and
none on its third. The dumbbell retained three, two and zero components
in the original order. The island has one component with zero boundary
patches at both 1.4 and 2.2 Å. The two checks took 6.71 and 6.58 s.
This comparison tests preservation of accepted reference results. It
does not rerun DFND or adjudicate new feature labels.

## Paired timing on the deeper well

One process per reader on `blind_well_d12_r6`, with the same interpreter,
replay script and archived input. Both reduced 1,433 signed pieces to the
same accepted result.

| Reader | Load and domain (s) | Geometry (s) | Integration (s) | Elapsed (s) | CPU (s) | Peak RSS (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `942e5bd` | 3.157 | 23.831 | 19.333 | 46.321 | 46.003 | 44.48 |
| `88c95fa` | 0.130 | 7.531 | 19.330 | 26.990 | 26.910 | 43.17 |

This pair used 41.7% less elapsed time. Peak RSS fell by 1.32 MiB.
A single pair on a shared host does not estimate variability or show
a general reduction in memory use. Integration now accounts for 71.6%
of the elapsed time on this example. Even eliminating all time through
geometry preparation would leave about 19.33 s. Profile the signed
integral before considering a native implementation. Keep serial
verification as the default while worker scaling and total worker
memory remain unmeasured on this revision.

Elapsed time starts at input reading and ends at the verification
result. It excludes interpreter startup, imports and the final digest
comparison. CPU includes that comparison. Load includes model checking.
Geometry covers construction of the checked session. Integration includes
the progress record and final reduction. The island rows assign the
whole verification after model reading to geometry. Peak RSS is the
process high-water mark in KiB, including imports.

## Reproduce a read

Use `MolI_dev@3.14` from the checkout root. Inspect available resources
before each invocation. These measurements used one logical CPU,
idle scheduling, nice 15, a 2 GiB address-space limit, 240 CPU seconds
and one thread per numerical library. Examples with the same panel
order in `plan.json` follow. The zero-based ranges are 0–43, 0–1 and
0–1 respectively.

```bash
python -m devtools.dfnd.replay_validator_geometry analytic_panel 10
python -m devtools.dfnd.replay_validator_geometry larger_systems 1
python -m devtools.dfnd.replay_validator_geometry island 0 \
    --island /fast_data_2/MolI/topomt/local_data/benchlab/closure-passage-island-controls-2026-12-05
```

For the earlier reader, extract `devtools/reference_validator` from
`git archive 942e5bd` into a fresh scratch directory. Use the current
replay script with that directory as the sole import root for the
checkout. Confirm the imported reader path before measuring.

```bash
PYTHONPATH="$previous" python -P -c 'import devtools.reference_validator as v; print(v.__file__)'
PYTHONPATH="$previous" python -P devtools/dfnd/replay_validator_geometry.py larger_systems 1
```

These reads exercise acceptance of existing scientific certificates.
They do not measure end-to-end construction, qualify a new installed
package, resume an old kernel's unfinished work or establish general
completeness on arbitrary molecular systems.

## Local validation

On Ixtlilton, 327 selected tests passed in bounded batches. These
covered 297 validator tests, two flattened-void shape checks and 28
documentation, tracking and comparison checks. The validator tests
include detached reading, malformed proofs, interruption, resume and
two-worker failure and recovery. The [archive test](../../../tests/test_reference_validator_geometry_replay.py)
also compares all 46 tracked model and scientific digests with the
original protocols in order. The two island replays require the shared
directory for a fresh check. Ruff, mypy for the validator and changed
Python files, the report index and the offline comparative register
passed. The full suite, installed builds, cross-platform checks and
remote CI remain outside this checkpoint.
