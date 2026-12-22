# From a square window to a passage

When does a short entrance become a channel? Start with two identical square
windows 15 Å apart. Add layers of four atoms from the left. The probe
can still travel in a straight line between the end windows in every case.
What changes is **where it can leave through a side**.

This control takes the 3.5 Å spacing of one [lattice window](../pathological_jittered_cube/lattice_exposure.md).
Every sphere has radius 1.88 Å. The probe radius is 0.4 Å. The convex hull,
the end apertures and the axial route stay fixed. The [protocol](protocol.md)
explains why the geometry gives an independent prediction.

```{figure} lateral_access.png
:alt: Nine axial profiles. The exposed part shrinks as layers are added. At four layers the midpoint is enclosed, but moving the gap to the middle exposes the midpoint. At seven layers the whole passage is laterally enclosed.

Each dot marks a layer of four atoms. The first and last layers stay in
place. The value of *k* counts added layers. Gold marks positions where a
probe on the axis can leave sideways at that height. Blue sections block
sideways escape. The dashed line marks the midpoint. The last column counts
connected openings on the hull, including both ends.
```

## Three observations

**One opening can split as the wall grows.** From zero through five added
layers, one opening connects all four sides. At six layers the corners
close, leaving four side windows. The number of exits rises from three
to six. At seven layers only the end windows remain.

**Moving the same gap changes access.** Compare *k* = 4 with the central gap.
Both have the same free volume, 10.423 Å of total enclosed length, three
openings and 32 impermeable boundary triangles. At the midpoint the first
blocks all lateral escape in the section. The second permits it through
every side. Their maximum graph depths also differ, six steps versus three.
These distances depend on the mesh.

**A short enclosed entrance can belong to an exposed region.** Without
an added layer the entrance is already enclosed for 1.461 Å. The first
extra layer changes the public family from `Percolating` to `Channel`.
That transition follows the first impermeable boundary triangles.
The middle of the passage still allows lateral escape.

## From the validator to Topography

The independent validator finds one connected interior in all nine cases.
Strict DFND with the SciPy mesh agrees on each opening and its owner in
Python and Rust. The table gives the length of the continuous enclosed
stretch starting at the left end. Values are rounded to 0.001 Å.

| Added layers | Enclosed from entry (Å) | Side exit at midpoint | Openings | Wall faces | Parent | Mouths |
| --- | ---: | --- | ---: | ---: | --- | ---: |
| 0 | 1.461 | Yes | 3 | 0 | Percolating | 0 |
| 1 | 3.336 | Yes | 3 | 8 | Channel | 3 |
| 2 | 5.211 | Yes | 3 | 16 | Channel | 3 |
| 3 | 7.086 | Yes | 3 | 24 | Channel | 3 |
| 4 | 8.961 | No | 3 | 32 | Channel | 3 |
| 4, central gap | 5.211 | Yes | 3 | 32 | Channel | 3 |
| 5 | 10.836 | No | 3 | 40 | Channel | 3 |
| 6 | 12.711 | No | 6 | 48 | Channel | 6 |
| 7 | 15.000 | No | 2 | 64 | Channel | 2 |

At six added layers, two of the 42 wet tetrahedra each contain **three
disconnected regions**. The validator checks each split with all 32 atoms
present. The 46 wet nodes join into a single interior component. Connecting
positions solely because they share a tetrahedron would create local
shortcuts in this example.

The reported families have `scope='topological_family'`. The public depth
profile retains three physical openings on the first parent even though it
has no registered `Mouth` children. For a shape interpretation, follow
the enclosed stretches and the exposed parts of the route separately.
The experiment leaves the general threshold for a morphological channel open.

## Can the orientation of the walls locate the gap?

Try the [boundary notebook](inspect_boundaries.ipynb). The two four-layer
prisms have the same total area of wall and the same area of openings.
They also give identical projected areas in **every direction**. Moving
the gap just rearranges the patches. At a fixed point inside the passage,
the nearest wall can hide an opening behind it.

| Observation at 0.40 Å | Gap near exit | Central gap |
| --- | ---: | ---: |
| Wall fraction of the whole boundary | 51.98% | 51.98% |
| Wall fraction in the central 3 Å | 99.95% | 2.01% |
| Direct exits at the midpoint, out of 8,192 directions | 200 | 5,440 |
| Direct exits at the free-volume centroid, out of 8,192 | 5,376 | 5,440 |

The centroid moves toward the gap. Comparing only the two centroids
would miss the contrast at the midpoint. Each sampled direction tests
a straight path. A probe can also follow a path that turns.

The [area protocol](wall_fraction_protocol.md) covers two band placements
and three probe radii. The [directional protocol](directions_protocol.md)
adds the well, groove, tube and shell controls. Save the following three
files together to explore the measurements locally.

- {download}`Boundary notebook <inspect_boundaries.ipynb>`
- {download}`Whole and local measurements <wall_fraction_v1.json.gz>`
- {download}`Projections and exit maps <directions_v1.json.gz>`

## Explore the records

Open the [system notebook](system.ipynb) for the length profiles and the
[DFND notebook](dfnd.ipynb) to trace an opening or inspect the split cells.
Both read local files and run independently. Save the notebooks beside
the three data files to explore them in Jupyter.

- {download}`System notebook <system.ipynb>` and {download}`DFND notebook <dfnd.ipynb>`
- {download}`Coordinates and layer selections <input_v1.json>`
- {download}`Independent reference <reference_v1.json>`
- {download}`Strict DFND observations and attribution <dfnd_v1.json.gz>`

These synthetic fixtures isolate side access. The study includes no
external detector comparison. For a bent route through an enclosed tube,
see the [narrow straight tube](../straight_tube_narrow_dense/index.md).
The [diffusion follow-up](diffusive_clock.md) uses the fully enclosed
square passage to compare exit times on the strict DFN with an independent
spatial calculation.

```{toctree}
:hidden:

protocol
system
dfnd
wall_fraction_protocol
directions_protocol
inspect_boundaries
diffusive_clock
```
