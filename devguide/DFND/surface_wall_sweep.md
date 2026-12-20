# Recover a joining band on a coplanar wall

**20 December 2026 · [#179](https://git.uibcdf.org/MolI/topomt/issues/179) and [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [BenchLab comparison](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/wall_sweep.md)
extends the [fixed-landmark study](surface_pass.md) with an automatic
selector for an explicit wall chart and a withheld row displacement.

## What is computed

Receive the floor sites from the positive-area wall inventory of
the strict DFN. On the projected power cell of a floor site, the
squared wall height is the expanded radius squared minus the
squared horizontal distance to its center. Reuse the exact planar
clipping primitive and split shared edges at all incident vertices.
The site cells cover the footprint, with strictly positive height
at their vertices. Concavity then implies positive height inside.

For an active height, each cell has a connected sublevel set for
each free portion of its polygonal boundary. In a cell intersected
by the excluded disk, radial projection away from a blocked point
in the cell takes free points to the polygon boundary without
crossing that disk. A wholly free cell has connected boundary.
On each edge the height function is concave. Its exact maximum
follows from the point of minimum distance to the generating site.
Activate each vertex at its height and each edge at its maximum.
This yields the connectivity of the wall sublevels on the stated
chart. Run events on rational squared heights and process each tie
atomically.

Retain the two lowest basin births, if unique as a pair. At the
first event connecting them, contract the older components and
keep the new crossings on simple joining routes. Representing
each crossing as a node before the block decomposition preserves
parallel passes. Report the connected event's actual supports and
limiting source atoms. A supplied boundary shape and coplanar floor
remain prerequisites for this prototype.

## Transfer of the prediction

The original graph has 26 vertices and 38 edges. Its two deepest
basins join at squared height `21/256 nm²` through two tied edges.
The case with the northern row displaced has 28 vertices and 40
edges. Both basin floors move to `y = 9/160 nm`. The first event
is at `75/1024 nm²` and only involves the northern edge between
atoms 6 and 7. The southern aperture opens at its original
height, as shown by the independent middle-section constraint.
After the earlier connection, this second aperture is a redundant
route between the already joined basins.

Lift the predicted points into the full DFN and require positive
spherical wall area from every reported limiting atom in the
incident regions. Verify the rank and location before evaluating
the analytic dividing plane or caps. The separate power-cell
certificates confirm the below-cap memberships and the full-hull
connectivity. Both Python and Rust clipping recover the same
observations on SciPy/Qhull. The selector is a BenchLab experiment.

## Replay

```bash
python -m devtools.benchlab.surface_wall_sweep reference "$scratch/wall_sweep_reference_v1.json.gz"
python -m devtools.benchlab.surface_wall_sweep observe "$scratch/python.json.gz" --backend python
python -m devtools.benchlab.surface_wall_sweep observe "$scratch/rust.json.gz" --backend rust
cmp "$scratch/python.json.gz" "$scratch/rust.json.gz"
```

The independent reference took 4.59 s and 153,160 KiB peak RSS
in `MolI_dev@3.14`. Both native runs took 7.17 s in total and
159,428 KiB peak RSS under the same single-CPU budget. The Rust
companion built from TopoMT `54deba838227e34c972b3865a69e6c953c5cf95b`
with `rustc` 1.100.0 had SHA-256
`98845a5d6b683b3c969d9353f1141c8fb5bcce01e2d10bc9d90d6704264db3c2`.
The two observation files were byte-identical with SHA-256
`8b929cf938d4344b13a9a48b9b28a82e59c93ce60018fb7383a3d351490100bd`.

The geometry, graph and measurements concern fixed synthetic systems.
For a later generalization, an interior join should be handled without
requiring a surface pass that lies outside the available wall chart.
