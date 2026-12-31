# surface_cleft

<!-- AUTO:build_synthetic_catalog -->
- **PDB:** `surface_cleft.pdb`
- **Atoms:** 1583 · **Probe:** 1.4 Å
- **Expected by construction:** deep radial cut compared with the open trench in [BenchLab](../../../docs/content/benchlab/synthetic/surface_cleft/index.md)
- **DFND families (significant):** Not characterized
<!-- /AUTO -->

## What to observe

A deep open depression with top radius 9 Å, bottom radius 2 Å, depth 16 Å,
spacing 2.2 Å, atomic radius 1.88 Å, zero jitter and seed 0. Inspect actual
openings, internal depth, occlusion and walls rather than assuming depth alone
defines a validated cleft.

## Why

Compare deep open relief with shallower depressions while retaining the actual
discrete wall geometry. Depth counts depend on the mesh and require their own
scale interpretation.

## DFND verdict

At 1.4 Å the strict shared-face query returns one Pocket and one Mouth.
Two equal transverse widths on the central line leave the overall shape
open. The significant-family column records a separate historical query.
