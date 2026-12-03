---
summary: Verify finite-hull DFND receiving on imaged periodic OpenMM frames and measure worker scaling.
issue: https://git.uibcdf.org/MolI/topomt/issues/172
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_trajectory_frames.py::test_periodic_image_certificate_excludes_exact_contact_and_skew
normative:
blocked_by: []
supersedes: []
---

# DFND on periodic OpenMM frames

## Simulation and molecular receiving

The pinned 1CRN structure was hydrogenated and solvated in a 4.4 nm cubic
box using Amber14 and TIP3P. OpenMM integrated the 7,848-particle solvated
system on the CPU platform with one simulation thread.
The nonbonded treatment uses PME with a 0.9 nm cutoff. The same fixed
box, 1 fs timestep, initial velocities and seeded Langevin setup are reused
in the live analysis and positions-only control of each process. The short
integration measures frame receiving and computational performance. The analyzed system
is the mapped set of 327 protein heavy atoms. Solvent and ions participate in
integration and are outside that DFND selection.

OpenMM reports positions by imaging each simulation molecule as a unit.
Before integration the receiver checks that the selection belongs to one
simulation molecule. The initial positions are translated by one box edge
to exercise the image selection. OpenMM moves the 642-particle protein
by one lattice vector. A bonded two-particle control verifies the same
operation across a box edge. The live and offline analyses retain the actual
box with each recoverable frame, and every positions-only control must agree
with all requested live coordinates and boxes.

## Geometric scope of the finite hull

The reporter uses a conservative test before invoking DFND. For an
orthorhombic box with edge lengths $L_d$ and selected coordinate extents
$S_d$, set $g=\min_d(L_d-S_d)$. Every nonzero periodic image translates a
site along at least one axis by at least that axis's box length. Its center
can be no closer to the original coordinate bounding box along that axis
than $L_d-S_d$. The bounding box contains the finite convex hull.
The image therefore cannot intersect the hull with a probe-expanded radius
when $g>\max_i(r_i+p)$. The implementation computes this comparison with
exact rationals for the received coordinates, box lengths and radii.
Contact or an inconclusive margin rejects the pilot frame before DFND runs.
The archive stores the positive excess above the largest expanded radius
for every sampled frame. The model establishes finite-hull topography of one
imaged protein in this setup. Contacts with solvent or other periodic
molecules, arbitrary cell shapes and assemblies split across molecules
require their own receiving contracts.

## Sustained sampling pilot

The measurement uses 512 integration steps per run, requesting a frame
every 64 steps. The synchronous and buffered modes receive the same inputs.
The two buffered modes block at capacity two and use the same CPU affinity
mask as the synchronous run. One OpenMM thread integrates, with one DFND
worker or two native workers applying the exact support kernel. The
positions-only control is measured separately for each run. The time
through analysis drain includes completion of accepted requests after the
last MD step. Per-frame latency measures capture to the returned Topography.
Independent offline rebuilds and comparison happen outside those timings.

The initial synchronous driver retained every complete Topography and reached
the 4 GiB process address-space ceiling. The benchmark now reduces each result
to its fingerprints within the callback and releases the Topography before
the next frame. Both observer styles include that reduction in elapsed work.
Their per-frame latency ends when Topography is available.

| Analysis | Positions-only control | End of integration | End of analysis | Median frame latency | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Synchronous, one worker | 19.75 s | 39.55 s | 39.55 s | 2.21 s | 417 MiB |
| Buffered, one worker | 19.88 s | 21.88 s | 24.15 s | 2.18 s | 451 MiB |
| Buffered, two workers | 18.73 s | 20.37 s | 22.70 s | 1.75 s | 456 MiB |

The three runs analyzed all eight frames. The requested snapshots, exact
finite-hull results, dry banks and public Topography matched across all
modes and in offline replay. The smallest sampled image margin was 1.30 nm.
Both buffered runs reached a queue high-water mark of one and never blocked
at capacity. Two workers lowered the median query latency from 2.18 to
1.75 s. The two positions-only controls also differed by 1.15 s, so the
1.45 s reduction through drain does not isolate the effect of the second
worker. One worker kept up with the selected reporting interval in this
pilot. These are individual bounded runs with eight latency observations
each.

The selected tests passed 76 cases. The existing nonperiodic synchronous
replay also matched its saved fingerprints.

[Measurement record](../DFND/corrections/periodic_openmm_frames_2026_12_03.json)

## Replay

```bash
record=devguide/DFND/corrections/periodic_openmm_frames_2026_12_03.json
python -m devtools.benchlab.openmm_frames --periodic --rust-library "$dfn_clip" --steps 512 --interval 64 --workers 1 --check "$record"
python -m devtools.benchlab.openmm_frames --periodic --rust-library "$dfn_clip" --steps 512 --interval 64 --policy block --capacity 2 --workers 1 --check "$record"
python -m devtools.benchlab.openmm_frames --periodic --rust-library "$dfn_clip" --steps 512 --interval 64 --policy block --capacity 2 --workers 2 --check "$record"
python -m pytest tests/test_dfnd_trajectory_frames.py
```
