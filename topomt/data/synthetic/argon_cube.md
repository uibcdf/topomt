# argon_cube

<!-- AUTO:build_synthetic_catalog -->
- **PDB:** `argon_cube.pdb`
- **Atoms:** 8 · **Probe:** 1.3 Å
- **Expected by construction:** 8 argon vertices of a cube with a nominal closure radius of 1.4 Å. The frozen PDB closes between 1.4005 and 1.4006 Å in [BenchLab](../../../docs/content/benchlab/synthetic/argon_cube/index.md)
- **DFND families (significant):** 1x void
<!-- /AUTO -->

- **Generator:** `argon_cube()` (cube sized for probe 1.4; probed here at 1.3)

## What to observe

A single `Void` occupies the center of the eight-atom cube at 1.3, 1.4 and
1.4005 Å. At 1.4006 Å the probe is excluded throughout the center hull.

## Why

The generator sizes the body diagonal for tangency at 1.4 Å. The PDB
rounds the half-side to 1.894 Å. This increases the closure radius to about
1.400504 Å for an atomic radius of 1.88 Å. Along any line to the origin the
distance to the closest vertex is nondecreasing, so the free center belongs
to one enclosed region while the hull stays covered.

## DFND verdict

The two backends agree with the exact reference on both sides of the rounded
threshold. The dry graph retains every tetrahedron and its face adjacency at
1.4006 Å. The [BenchLab unit](../../../docs/content/benchlab/synthetic/argon_cube/index.md)
records the four tested probes and the checked inputs.
