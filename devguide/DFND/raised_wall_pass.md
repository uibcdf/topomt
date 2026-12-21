# Locate a surface pass with noncoplanar atom centers

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [BenchLab transfer](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/raised_wall.md)
raises the center atom of the asymmetric floor and keeps its hull
and probe. The different elevations give each horizontal cut its
own projected power diagram.

## Predictor and independent check

The exact polygons of free centers at fixed heights reuse the
native power-cell skeleton and strict point location. Their
projection is nested throughout the search window. Every floor
center is below the lower limit and the roof balls are above the
upper limit. The preflight found two large and two small pieces
in the lower section. The geometry and caps were retained. The
predictor selects the two greatest areas only when their outward
intervals separate them from the rest.

Lift a witness from each piece to each subsequent section and
bisect their first connection. After finding the bracket, locate
the upper point of each exposed sphere-pair intersection circle
whose height falls within it. The retained pair must locally
bridge the two candidate pieces. Verify a rational transverse
segment by exact all-atom predicates above and below the bracket.
Keep the source atoms and the ordered DFN trace at the upper
height. Require the bridge verification in addition to agreement
in height. The selector can abstain when the pair support is
ambiguous.

The exact middle-column circle formula and capped power-cell
reference give independent evidence. The formula brackets the
first pass at $z\simeq0.29485231009$ nm, $y\simeq0.20897046202$
nm and $x=0$. The detector's enclosing interval has width less
than $10^{-7}$ nm. The bridge traverses the gap between atoms 6
and 7. It is 0.078125 nm long and has the two distinct tracked
pieces at its endpoints below the barrier. The two limiting
atoms have positive wall area in native region 0 on the tested
mesh. The second pass opens at approximately 0.30745058781 nm.

The independent capped inventories are four regions and four
openings below the first pass and one region and one opening at
both higher caps. The middle section has zero, one and two free
apertures respectively. The full volume independently has one
region and one opening. This experiment validates localization
on a noncoplanar floor in the certified monotone window. The
[overhang transfer](overhang_pass.md) uses geometric events to
track cuts that can split, join and close again.

## Replay

```bash
python -m devtools.benchlab.raised_wall_pass reference "$scratch/raised_wall_reference_v1.json.gz"
python -m devtools.benchlab.raised_wall_pass observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.raised_wall_pass observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The combined native observations took 6.16 s and 159,860 KiB peak
RSS in `MolI_dev@3.14` under the registered single-CPU limits.
Both clipping backends used the same Qhull triangulation supplied
by SciPy 1.18.1. The isolated Rust companion was built from TopoMT
`d4f4e2d51581f21539babd80803e1e1dc9aabf68` with `rustc` 1.100.0
and had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
Both observation files were byte-identical with SHA-256
`f51ea6fed4b33e8e91a5d7877c7593ad0ea80985db40b5a74ed5946d67c2dc02`.
