---
summary: Verify staged OpenMM snapshots and measure repeated continuous DFND runs on periodic 2LYZ.
issue: https://git.uibcdf.org/MolI/topomt/issues/175
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_trajectory_frames.py::test_openmm_staged_replay_requires_the_bound_archive_and_all_step_dispositions
normative:
blocked_by: []
supersedes: []
---

# Continuous periodic DFND on a longer lysozyme trajectory

The periodic 2LYZ pilot now runs for 1,152 uninterrupted 1 fs OpenMM steps
and requests nine snapshots at 128-step intervals. It uses the pinned 1,001
protein heavy atoms, the 20,475-particle solvated cubic box, deterministic
CPU OpenMM settings, a 1.4 Å probe and strict shared-face DFND. The experiment
extends the 640-step and 384-step pilots on the same molecular model.
[Molecular preparation](dfnd_periodic_lysozyme.md)
· [High-cadence pilot](dfnd_periodic_lysozyme_high_cadence.md)

## Staged control and verification

The positions-only control stores full-precision coordinates in an NPZ
archive with its original-to-prepared atom map, integrator seeds, steps,
times, boxes, isolation margins and individual coordinate digests. Each live
run recreates the same starting state, integrates continuously and compares
all requested snapshots to that archive. Its receipt binds the archive by
SHA-256. The blocking queue includes one background consumer with a capacity
of two accepted snapshots, including the active frame. The live timing ends
after all accepted work drains.

The offline command loads the pinned molecular selection from disk and
recomputes the periodic image certificates from the archived coordinates.
It verifies an inclusive range of accepted steps against a bound live receipt
without integrating OpenMM. The combined benchmark invocation still performs
its offline replay in the same process. Staging allows separate resource
limits for capture, each complete live run and offline verification.

The positions-only control took 140.91 s. The previous 640-step and 384-step
studies share one sampled step each with this run. Their coordinates, periodic
boxes and scientific fingerprints agree at steps 640 and 384 respectively.

## Repeated measurements

The trial order was one, two, two and one native workers. Every trial starts
from the same prepared state and runs through drain before another begins.
Each process had a 270 s CPU-time limit and a 300 s wall-time limit. Resource
totals record setup and execution. The timed live columns start at integration.

| Workers | Trial | OpenMM integration | Through drain | Median frame latency | Median service time | Peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | A | 139.94 s | 147.97 s | 8.15 s | 8.74 s | 589 MiB |
| 2 | A | 126.90 s | 134.06 s | 6.00 s | 6.52 s | 571 MiB |
| 2 | B | 121.74 s | 128.72 s | 5.72 s | 6.25 s | 590 MiB |
| 1 | B | 137.99 s | 145.59 s | 7.37 s | 7.86 s | 588 MiB |

Every trial analyzed nine frames. Queue occupancy peaked at one in every
trial, with no skipped frames or blocking at capacity. One worker kept pace
at this sampling interval. The median time to deliver each Topography and the
median service time per frame were both lower in the two-worker trials. The
total wall time also varied with OpenMM integration, which took 121.74–139.94 s
across trials. The measured end-to-end advantage includes this variation.

The atom map, requested snapshots and scientific fingerprints agreed across
all four live runs. The smallest certified lower bound on separation from a
probe-expanded periodic image was 1.31 nm. Offline verification uses the
one-worker A receipt as the reference for both ranges. The three other receipts
agree with it on every frame. Together the two offline processes cover
all nine snapshots, including the raw DFND graph, promoted features, dry banks
and recoverable boxes. The five-frame and four-frame checks took 36.51 s and
29.64 s, with peak RSS of 459 MiB and 460 MiB respectively.

The 113 selected tests passed. Crambin reproduced its earlier periodic
checkpoint through the staged commands and the combined command.

## Replay

```bash
snapshots=devguide/DFND/corrections/periodic_lysozyme_sustained_2026_12_03.npz
record=devguide/DFND/corrections/periodic_lysozyme_sustained_2026_12_03.json
python -m devtools.benchlab.openmm_frames --system 2lyz --periodic --steps 1152 --interval 128 --capture-snapshots capture.npz
python -m devtools.benchlab.openmm_frames --system 2lyz --periodic --steps 1152 --interval 128 --policy block --capacity 2 --rust-library "$dfn_clip" --workers 1 --from-snapshots "$snapshots" --check "$record" > live.json
python -m devtools.benchlab.openmm_frames --from-snapshots "$snapshots" --rust-library "$dfn_clip" --verify-receipt live.json --stop-step 640
python -m devtools.benchlab.openmm_frames --from-snapshots "$snapshots" --rust-library "$dfn_clip" --verify-receipt live.json --start-step 768
```

Set `dfn_clip` to the compiled development kernel. Repeat the live command
with `--workers 2` to check the second worker mode. The first command regenerates
the control in `capture.npz`. The live and verification commands read the retained
archive. Both offline ranges cover the nine requests in the retained blocking runs.
[Frozen snapshots](../DFND/corrections/periodic_lysozyme_sustained_2026_12_03.npz)
· [Measurement and replay record](../DFND/corrections/periodic_lysozyme_sustained_2026_12_03.json)

Biological feature correspondence over longer ensembles and installation of
the native backend have their own acceptance criteria.
[#154](https://git.uibcdf.org/MolI/topomt/issues/154)
· [#176](https://git.uibcdf.org/MolI/topomt/issues/176)
