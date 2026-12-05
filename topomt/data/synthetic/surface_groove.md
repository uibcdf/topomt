# surface_groove

<!-- AUTO:build_synthetic_catalog -->
- **PDB:** `surface_groove.pdb`
- **Atoms:** 240 · **Probe:** 1.4 Å
- **Expected by construction:** elongated open trench with a checked longitudinal route and one upper opening in [BenchLab](../../../docs/content/benchlab/synthetic/surface_groove/index.md)
- **DFND families (significant):** Not characterized
<!-- /AUTO -->

## What to observe

An elongated open trench carved into a finite slab. The registered generator
uses length 24 Å, trench radius/depth 6 Å, spacing 3 Å, atomic radius 1.88 Å,
zero jitter and seed 0. Inspect residence, hull openings and passage along the
trench.

## Why

The longitudinal and upward segments of this elongated concavity test
accessibility along two distinct directions.

## DFND verdict

At 1.4 and 2.2 Å the independently checked region supports a 16 Å longitudinal
route and reaches one upper hull opening. Both strict backends return one
`Pocket` with one `Mouth`. The [BenchLab unit](../../../docs/content/benchlab/synthetic/surface_groove/index.md)
records the extent of the checked routes and the public hierarchy.
