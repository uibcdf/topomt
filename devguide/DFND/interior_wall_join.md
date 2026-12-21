# Certify a wet join between disconnected wall supports

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [BenchLab transfer](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/interior_only.md)
keeps the [original two depressions](surface_pass.md) and changes
their supporting floor to a pair of detached walls.

## Independent evidence and observed graph

Each floor bank contains the same eight local sites around its
depression. The closest expanded floor balls are 0.0625 nm from
the plane $x=0$ and the roof balls clear it by more. The projection
bound holds over the entire 0.375 nm² section inside the hull.
Every continuous path between the two basins crosses that plane.
The exact segment checker accepts a 1.6240234375 nm polyline and
the full-hull power-cell checker gives one region and one opening.

The native detector selects the floor banks from the overlap groups
and the positive-area wall inventory. Each bank's chart supplies
its lowest point, at $(x,y)=(\pm0.625,0)$ nm and wall height
0.1875 nm. Both lifted points have positive measured wall area from
the four supporting atoms. Their native region IDs are 13 and 23 in
the recorded mesh. A minimum graph path uses five crossings, and
the first shared bottom-up level is zero with both endpoints at
depth one. The same combination of graph measurements occurs in
the original case with wall passes. The checked interior polyline
is a separate geometric route and follows a different set of
crossings from the minimum-hop choice.

## A conservative negative test

A point within distance $t$ of the atomic wall belongs to at least
one expanded ball dilated by $t$. The union of those closed balls
contains the admissible wall layer. Distinct components of the
union certify that the corresponding wall supports cannot be
connected within the layer. Keep every atom in the overlap test,
including upper and hidden sites. Use exact closed-ball comparisons
so a tangent contact remains a possible connection in the bound.
The test uses the supporting atoms of the wall endpoints. The
probe-center route uses their lifted witnesses in the free region.

In this model the test separates the two wall supports at 0 and
0.05 nm. At 0.0625 nm the nearest inflated balls touch, leaving
the result unresolved. The original continuous wall also gives
an unresolved result from this bound. There the
[wall-height sweep](surface_wall_sweep.md) provides the positive
evidence for a connection. A common overlap group is compatible
with both connected and disconnected physical wall patches.

The [registered parent query](surface_wall_sweep.md#registered-parent-query)
exposes this negative control alongside the two positive wall controls.
It preserves the interior route and reports the unresolved tangency on
the same wet parent.

## Replay

```bash
python -m devtools.benchlab.interior_wall_join reference "$scratch/interior_only_reference_v1.json.gz"
python -m devtools.benchlab.interior_wall_join observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.interior_wall_join observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The combined native observations took 5.93 s and 160,596 KiB peak
RSS in `MolI_dev@3.14` with the registered single-CPU limits.
Both clips used the Qhull triangulation supplied by SciPy 1.18.1.
The Rust companion built from TopoMT `6b2120b4f12ad7ba8535f3803e09000b399bb398`
with `rustc` 1.100.0 had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The two observations were byte-identical with SHA-256
`94075e22fbfa47639465b91aacf40d1da47519382dd27f9b3fb3050a7a88aa1c`.

The checked result is a fixed-probe negative control for atomic wall
continuity. The [raised-wall transfer](raised_wall_pass.md) adds
positive localization on a noncoplanar floor over a certified
monotone range of cuts.
