---
summary: Measure buffered periodic DFND on pinned lysozyme and bound candidate memory.
issue: https://git.uibcdf.org/MolI/topomt/issues/173
status: resolved
opened: 2026-12-03
closed: 2026-12-03
severity: medium
verification: measured
area: [dfnd, performance]
guard: tests/test_dfnd_trajectory_frames.py::test_periodic_openmm_replay_rejects_a_changed_original_atom_map
normative:
blocked_by: []
supersedes: []
---

# DFND on periodic lysozyme frames

The benchmark uses the pinned 2LYZ PDB with 1,001 protein heavy atoms and 101
crystallographic waters. The reporter checks atom order and coordinates across
the OpenMM and MolSysMT readers. It removes the archived waters before
hydrogenation and preparation with Amber14 and TIP3P. The protein has 1,960
particles after hydrogenation. The 20,475-particle solvated system uses a 6.0 nm
cubic box, PME with a 0.9 nm cutoff, a 1 fs timestep and one OpenMM CPU thread.
[Pinned input and single-frame controls](dfnd_shared_supports_workers.md)

DFND analyzes the 1,001 mapped heavy atoms with a 1.4 Å probe and the strict
shared-face policy. The measurement retains both original PDB indices and
prepared OpenMM indices. Before integration OpenMM images the protein as one
molecule, applying the same lattice translation to all selected atoms. Each
sampled frame carries its box and a positive certificate that probe-expanded
copies of the protein stay outside its finite hull.
[Geometric criterion](dfnd_periodic_openmm_frames.md#geometric-scope-of-the-finite-hull)

## Bounded temporary memory

The first larger offline rebuild reached the 4 GiB address-space limit while
allocating residence candidates. With residence in blocks, the next diagnostic
run reached the same limit while allocating distances for face-gate candidates.
Residence now processes up to 2,048 tetrahedra per block. Gate capacity processes
up to 1,024 faces per block and evaluates distances only for finite candidates
inside nondegenerate faces. The winning candidate order stays local to each
tetrahedron or face. The final output arrays still have one row per mesh item.

The isolated controls use the same ordinary Delaunay mesh of the pinned 2LYZ
coordinates and van der Waals radii. Each row below represents four timings in a
fresh single-core process. Peak RSS covers that process and its imports. All
five residence outputs and all three gate outputs match byte for byte before
and after the changes.

| Operation | Mesh items | Median before | Median after | Peak RSS before | Peak RSS after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Residence | 6,466 tetrahedra | 0.323 s | 0.373 s | 372 MiB | 301 MiB |
| Gate | 12,989 unique faces | 0.207 s | 0.113 s | 362 MiB | 271 MiB |

The residence limit trades some local runtime for lower peak memory. The face
pass takes less time and also lowers peak memory. The selected limits apply
to intermediate arrays in these operators. Other memory requirements still
grow with the geometrical input and the returned Topography.

## Sustained sampling pilot

An initial 768-step run with six samples was terminated before it produced a
receipt. The paired run uses 640 steps with a frame every 160 steps under the
same limits. Both runs use one background consumer, with a blocking queue of
capacity two including the active frame. One or two Rust workers execute the
shared-support calculations within each frame. Each run has its own
positions-only control and verifies every accepted frame against an offline
rebuild. The timing through drain includes all accepted work and the summary
of each returned Topography. Frame latency ends when Topography is available.
Peak RSS includes setup and replay.

| Native workers | Positions-only control | End of integration | End of analysis | Median frame latency | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 72.19 s | 67.63 s | 75.56 s | 7.35 s | 586 MiB |
| 2 | 62.36 s | 68.34 s | 75.79 s | 5.78 s | 569 MiB |

Both runs analyzed all four requested frames and verified each against its
offline reconstruction. The worker modes matched on step, coordinates, box,
atom map and the recorded Topography and dry-side fingerprints. The smallest
certified lower bound on separation from an expanded periodic image was 1.31 nm.
Both queues reached a high-water mark of one without blocking or dropping a
frame. Two workers reduced the median frame latency by 21%. The runs ended
within 0.23 s of each other through drain, while the positions-only controls
varied by 9.83 s. These single runs of four frames support one worker keeping
pace at this cadence. They leave the throughput benefit of a second worker at
higher reporting rates open.

The 110 selected tests passed. The periodic and nonperiodic 1CRN replays and
all six synthetic tube profiles matched their saved references. The tube
checks include the wet and dry graphs and public feature identities.

## Replay and remaining scope

```bash
record=devguide/DFND/corrections/periodic_lysozyme_2026_12_03.json
python -m devtools.benchlab.openmm_frames --system 2lyz --periodic --rust-library "$dfn_clip" --steps 640 --interval 160 --policy block --capacity 2 --workers 1 --check "$record"
python -m devtools.benchlab.openmm_frames --system 2lyz --periodic --rust-library "$dfn_clip" --steps 640 --interval 160 --policy block --capacity 2 --workers 2 --check "$record"
python -m pytest tests/test_dfnd_geometry_primitives.py tests/test_dfnd_trajectory_frames.py
```

Set `dfn_clip` to the compiled development kernel. The measurement record
includes its source revision and digest, the runtime settings, the atom map
and the reference fingerprints for all four frames.

[Measurement and replay record](../DFND/corrections/periodic_lysozyme_2026_12_03.json)

This short trajectory tests receiving and throughput at one cadence.
Biological feature correspondence over trajectories remains in [#154](https://git.uibcdf.org/MolI/topomt/issues/154).
The dry-cell filter remains in [#158](https://git.uibcdf.org/MolI/topomt/issues/158).
The kernel remains a development backend. Local checks cover Python 3.14 and
the selected tests. The full release matrix remains tracked in
[#74](https://git.uibcdf.org/MolI/topomt/issues/74).
