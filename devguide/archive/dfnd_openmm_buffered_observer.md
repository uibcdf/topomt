---
summary: Measure exact live DFND receiving with bounded background analysis and explicit OpenMM backpressure.
issue: https://git.uibcdf.org/MolI/topomt/issues/171
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_trajectory_frames.py::test_openmm_queue_records_skipped_steps_and_drains_accepted_work
normative:
blocked_by: []
supersedes: []
---

# Buffered observation of strict DFND in OpenMM

This study extends the [synchronous crambin pilot](dfnd_openmm_protein_reporter.md)
with a single background consumer. The reporter transfers independently
owned coordinates in source-atom order with the OpenMM step and time. The
consumer analyzes those positions with the standard DFND query.
The queue capacity includes the active job and any accepted waiting job.
At capacity, `block` waits for the oldest result and accepts the new
snapshot. `skip` records the new step as omitted and lets integration
continue. Every requested snapshot has a step, time and coordinate digest,
including omitted steps. Accepted jobs are drained when integration ends.
A failed analysis propagates to the caller.

The benchmark retains the reference snapshots for offline verification and
the consumer retains only fingerprints of completed results. The queue
limits accepted jobs. The bounded benchmark record grows with the number
of requested snapshots.

## Scientific check

The two cadences use the same seeded 642-particle nonperiodic crambin setup
with one OpenMM simulation thread and the same 327 heavy atoms analyzed by
DFND. Each mode runs a positions-only control from the same initial state.
Every requested coordinate digest, including omitted snapshots, matches the
control. Every accepted asynchronous result matches a complete offline
`Topography` for its snapshot, including the complete raw graph, dry banks
and recoverable step identity.

Replay of a skip run checks all input snapshots and every accepted result
against a frozen full set. Which steps are omitted depends on scheduling,
so replay checks their complete disposition and exact output rather than
fixing a historical subset as an expected sequence.

## Measurement protocol

The OpenMM intervals are 8 steps over 64 steps and 32 steps over 128 steps.
Each run uses one DFND native worker and a process affinity mask of two CPU
cores on Ixtlilton. The buffered modes use capacity two. The synchronous mode
measures integration through the last step with all reports handled inline.
For the background modes, record both the time to finish integration and
the time to finish integration and drain outstanding analyses. The
latter includes computing the comparison fingerprints in the background.
Per-frame latency measures capture to completed `Topography`. The record
separates time before analysis and time inside the query.

## Results on the two report cadences

| Report interval | Policy | Analyzed / requested | Positions-only control | End of integration | End of analysis | Snapshot p95 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 8 steps | Synchronous | 8 / 8 | 6.79 s | 27.72 s | 27.72 s | 2.91 s |
| 8 steps | Block | 8 / 8 | 6.94 s | 15.82 s | 20.48 s | 6.41 s |
| 8 steps | Skip | 4 / 8 | 7.13 s | 7.00 s | 10.84 s | 4.46 s |
| 32 steps | Synchronous | 4 / 4 | 14.08 s | 23.26 s | 23.26 s | 2.50 s |
| 32 steps | Skip | 4 / 4 | 13.89 s | 15.26 s | 17.87 s | 3.34 s |

At the faster cadence, blocking completed all analyses about 26% sooner
than the synchronous run, with 8.71 s spent blocking at capacity and a
higher latency per snapshot. Skipping let integration finish close to the
positions-only control. The omitted steps were 24, 32, 48 and 64 in that
trial. At the slower cadence the background consumer completed all four
reports and its queue high-water mark was one. End-to-end time was 23%
lower than the synchronous trial.

The faster skip case repeated in a fresh process and matched the saved
scientific evidence. It completed integration in 6.89 s and drained by
10.90 s. The legacy synchronous replay also matched its earlier frozen
fingerprints. The selected regression run passed 73 tests.

These are short paired observations. The p95 estimates use four or eight
samples. A change in host load can change both latency and which steps a
skipping policy omits. This experiment validates nonperiodic receiving and
backpressure on a small protein. Production integration with periodic
imaging, workflow-level attribution and sustained analysis has its own
qualification.

[Complete timings and snapshot fingerprints](../DFND/corrections/openmm_buffered_observer_2026_12_03.json)

## Replay

```bash
record=devguide/DFND/corrections/openmm_buffered_observer_2026_12_03.json
python -m devtools.benchlab.openmm_frames --rust-library "$dfn_clip" --steps 64 --interval 8 --policy block --capacity 2 --check "$record"
python -m devtools.benchlab.openmm_frames --rust-library "$dfn_clip" --steps 64 --interval 8 --policy skip --capacity 2 --check "$record"
python -m devtools.benchlab.openmm_frames --rust-library "$dfn_clip" --steps 128 --interval 32 --policy skip --capacity 2 --check "$record"
python -m pytest tests/test_dfnd_trajectory_frames.py
```
