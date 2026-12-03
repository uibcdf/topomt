---
summary: Measure latency and verify a synchronous strict DFND reporter during a bounded OpenMM crambin run.
issue: https://git.uibcdf.org/MolI/topomt/issues/170
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_trajectory_frames.py::test_openmm_source_rows_follow_atom_identity_across_hydrogen_insertion
normative:
blocked_by: []
supersedes: []
---

# Synchronous DFND during an OpenMM crambin run

The [pilot](../../devtools/benchlab/openmm_frames.py) prepares the pinned
1CRN structure with Amber14 and OBC2 implicit solvent on the OpenMM CPU
platform with one simulation thread. It adds hydrogens at pH 7 to give 642
particles, minimizes with a cap of 25 iterations, and starts both integrations
from the same coordinates and seeded velocities. The Langevin middle
integrator uses a 1 fs step at 300 K and an inverse friction time of 1 ps⁻¹.
The sample is nonperiodic. It covers 24 MD steps and reports positions at
steps 8, 16 and 24.

Each requested snapshot maps to the 327 original heavy atoms by chain,
residue ID, insertion code, atom name and element. The run without DFND still
records the same positions. Its snapshots were bitwise identical to those
from the live analysis at each report. The synchronous path reached every
requested step. Every live `Topography` matched a complete offline rebuild of
the same snapshot, including the raw graph, dry banks, public relations and
recoverable step-specific coordinates. The one- and two-worker Rust contexts
also matched each other. This exercise uses the development-native kernel and
leaves the public API unchanged.

## Observed latency

| DFND workers | 24 steps with positions only | 24 steps with live DFND | Median latency per snapshot | Peak process RSS |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 2.55 s | 9.86 s | 2.39 s | 456 MiB |
| 2 | 2.59 s | 8.51 s | 1.95 s | 474 MiB |

Each row is one paired experiment, with initial preparation and offline
verification outside the timed interval. The 8-step report interval is a
deliberately demanding observer schedule. At two workers the synchronous
analysis increased elapsed integration time by a factor of 3.28 in this
short run. A fresh two-worker replay recovered the same fingerprints and
took 8.07 s, with a median report latency of 1.90 s.
The host and platform, buffering policy, system size and reporting
cadence all matter for longer production runs. The step counts and latency
measure source receiving and computation. The protein trajectory supplies
no independent reference for biological opening or closing events.

[Full record and fingerprints](../DFND/corrections/openmm_protein_reporter_2026_12_03.json)

```bash
python -m devtools.benchlab.openmm_frames --rust-library "$dfn_clip" --workers 2 --check devguide/DFND/corrections/openmm_protein_reporter_2026_12_03.json
python -m pytest tests/test_dfnd_trajectory_frames.py tests/test_dfnd_shared_faces.py
```
