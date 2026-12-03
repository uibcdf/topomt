---
summary: Measure queue backpressure and native worker scaling at a higher periodic OpenMM reporting cadence.
issue: https://git.uibcdf.org/MolI/topomt/issues/174
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_trajectory_frames.py::test_openmm_queue_blocks_at_capacity_and_propagates_worker_failure
normative:
blocked_by: []
supersedes: []
---

# DFND at a higher OpenMM reporting cadence

The first periodic 2LYZ pilot analyzed a frame every 160 steps with one and
two native workers. Neither run reached the blocking limit. The follow-up
uses the same pinned protein, atom map, 1.4 Å probe, molecular imaging and
strict shared-face query. It requests eight frames at 48-step intervals over
384 steps. OpenMM integrates the 20,475-particle solvated system with one CPU
thread. DFND analyzes the 1,001 selected heavy atoms. Each process uses the
same three-core affinity, a 4 GiB address-space limit and the same compiled
Rust development kernel.
[Preparation and slower-cadence pilot](dfnd_periodic_lysozyme.md)

## What the queue measures

There is one background consumer. Its native workers cooperate on one frame at
a time. The capacity of two includes that active frame. Under the blocking
policy, the reporting step waits for the oldest accepted analysis when capacity
is full. The benchmark records each blocking step and the total time spent
waiting. The elapsed time through drain includes the work outstanding at the
end of integration.

Each frame reports the time until it entered analysis, the query time and
the service time including fingerprint generation. The queue occupies that
slot through fingerprint generation. Latency starts at capture and ends when
`Topography` is available. Every run has its own positions-only control. The
benchmark reconstructs each accepted snapshot offline outside the drain time.

## Paired results

| Native workers | Positions-only control | End of integration | End of analysis | Blocking steps | Time blocked |
| --- | ---: | ---: | ---: | --- | ---: |
| 1 | 39.91 s | 52.74 s | 68.51 s | 288, 336, 384 | 4.31 s |
| 2 | 46.91 s | 41.97 s | 56.38 s | 384 | 1.27 s |

| Native workers | Median frame latency | Maximum frame latency | Median service time | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 1 | 11.98 s | 17.86 s | 7.90 s | 582 MiB |
| 2 | 8.55 s | 15.23 s | 6.07 s | 574 MiB |

Both worker modes analyzed all eight frames and reproduced their offline
reconstruction. Coordinates, periodic boxes, atom mapping, raw graph, public
Topography and dry-bank fingerprints agreed between the modes. The minimum
certified lower bound on separation from a probe-expanded periodic image was
1.29 nm.

Both queues reached capacity. Two workers reduced the observed delay through
drain by 12.13 s and reduced the accumulated time blocked by 3.03 s. Backlog
grew over the run in both cases. These are single runs of eight frames per
mode, and their positions-only controls differed by 7.00 s. The difference
through drain includes run-to-run variation in MD timing. The service times
and blocked steps record the queue behavior directly.

The 111 selected tests passed. The periodic 1CRN replay also matched its saved
reference with the new timing fields present.

## Replay

```bash
record=devguide/DFND/corrections/periodic_lysozyme_high_cadence_2026_12_03.json
python -m devtools.benchlab.openmm_frames --system 2lyz --periodic --rust-library "$dfn_clip" --steps 384 --interval 48 --policy block --capacity 2 --workers 1 --check "$record"
python -m devtools.benchlab.openmm_frames --system 2lyz --periodic --rust-library "$dfn_clip" --steps 384 --interval 48 --policy block --capacity 2 --workers 2 --check "$record"
python -m pytest tests/test_dfnd_trajectory_frames.py
```

Set `dfn_clip` to the compiled development kernel. Replay checks the input and
output fingerprints. Timing and the particular steps that block can vary with
scheduling.
[Measurement record](../DFND/corrections/periodic_lysozyme_high_cadence_2026_12_03.json)

Sustained performance on a longer trajectory is tracked in
[#175](https://git.uibcdf.org/MolI/topomt/issues/175). The installed Rust
backend has its own qualification in [#176](https://git.uibcdf.org/MolI/topomt/issues/176).
The full package matrix remains tracked in [#74](https://git.uibcdf.org/MolI/topomt/issues/74).
