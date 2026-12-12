# Does a wider passage mark the chamber boundary?

The east arm leaves the chamber at 2.5 Å from the center. At 5 Å
it narrows again. **The second restriction has the smaller free area.**
A rule that cuts at the cheaper separator puts an extra 2.5 Å of
the arm on the chamber side. It does so on all five meshes.

[Inspect the measurements in Jupyter](inspect_branch_measures.ipynb).
For a local run, save these four files together.

{download}`Notebook <inspect_branch_measures.ipynb>` ·
{download}`Graphs and equal crossings <branch_mesh_results_v1.json.gz>` ·
{download}`Volumes <branch_support_v1.json.gz>` ·
{download}`Areas and walks <branch_areas_v1.json.gz>`

## What changes when we change the mesh?

We use the same [five meshes](branch_mesh.md) of the tighter north
geometry. In four of them, a small sphere buried inside another one
changes the tetrahedra while leaving the probe's accessible space
unchanged. The [registered comparison](branch_measures_protocol.md)
uses two probe radii.

1. At **1.337890625 Å**, identify separate regions at the center and
   in the first and second spans along each arm. The spans run from
   2.5 to 5 Å and from 5 to 7.5 Å along their axes.
2. At **0.9375 Å**, find the wet nodes containing each earlier region.
   We call the resulting set of open nodes its *footprint*. All four
   arms now communicate. A walker starts in the first span and stops
   on reaching the central footprint, the second span's footprint or
   the ocean.

The independent validator gives **37.85865 Å³** for the free volume
inside the hull at the open radius. Each mesh recovers that volume.
Do the individual footprints also cover the same space?

The table compares each footprint with the free part of a fixed box.
The central cube has sides of 2.5 Å. The span boxes have the same width
across the arm. The central footprint covers the whole free core
(12.765 Å³) and extends beyond it. The last two columns show how much
of each first box lies **outside its own footprint**.

| Buried site | Extra central volume (Å³) | East missed | North missed |
| --- | ---: | ---: | ---: |
| None | 6.599 | 0.00% | 1.09% |
| East, inner | 5.943 | 0.71% | 1.09% |
| East, outer | 5.943 | 8.32% | 1.09% |
| North, inner | 5.870 | 6.74% | 16.96% |
| North, outer | 6.022 | 5.33% | 13.12% |

The missed volume belongs to open nodes outside all five footprints.
It remains accessible. The cube samples the core and leaves the
chamber boundary unspecified. The extra central volume measures
the extent of the target. It carries no penalty in this test.

## Give the walker more ways through wider passages

Within each mesh we keep the same starts and targets. The first
walk gives equal weight to each connected crossing. The second chooses
a crossing in proportion to the free area available to the probe center. We first
give each starting node the same weight. We repeat with weights
proportional to the larger probe's free volume in the first box.
In this experiment one target is always reached before the ocean.

```{figure} branch_measures.png
:alt: With volume starts the area walk favors the center in four east rows and all five north rows. The north inner edit moves the east probability just below one half.

Each line connects two walks on the same mesh, starting by volume.
Right of the dashed line the walker favors the center. The east first
span belongs outside the chamber, the north first span inside.
```

Moving the buried site from the inner to the outer north position
changes the east center-first probability from **49.75% to 73.40%**
with area weights and volume starts. With equal starting nodes it
changes from **48.97% to 71.97%**. Both preparations favor the
correct side in just one east row. They agree with the registered
north window in all five rows. These are five versions of one
physical case. They cannot estimate accuracy on other systems.

## The smallest cut has a different purpose

Separate the center from the second span. The cost is the total
free area of all finite crossings removed. Repeat while requiring
the entire first span to stay on one side, then on the other.

| Arm | Free minimum (Å²) | Keep first with center (Å²) | Keep first with second (Å²) | Correct side for first |
| --- | ---: | ---: | ---: | --- |
| East | 0.41165 | 0.41165 | 0.65485 | Second |
| North | 0.41165 | 0.41165 | 0.99008 | Center |

All five meshes give the same rounded costs. After scoring, we
removed the passages in each of the two physical planes and checked
which groups stayed connected. The plane at 5 Å reproduces the
cheaper cost in both arms. The plane at 2.5 Å reproduces the other.
The areas also lie within the independent [square tiling bounds](branch_attachment.md).

The north window lies at 5 Å, where the cheaper cut works. In the
east the 5 Å restriction lies further along the channel. A narrow
passage can be useful to locate even when it does not mark the
chamber exit. Neither measurement justifies automatic chamber
placement in `Topography`. These walks have no physical clock.

## How to check the result

- The volume calculation separates all 13 tetrahedra with multiple
  free regions. Independent integrations check those regions, the
  full hull and each fixed box. The archives retain partial overlaps.
- A face can contain several disconnected passages. When opposite
  diagonals meet, each overlap counts once. Its area contributes
  to the checks on both original sides. All 80 such crossings
  across the five meshes have positive lower bounds.
- Outward bounds propagate through the walks and cuts. An exact
  rational solve and a sparse numerical solve check the midpoint
  conductances. Direct enumeration checks both endpoints of all
  30 minimum costs. A decision requires separated bounds and, for
  a walk, agreement of the two preparations.

From the checkout, regenerate both archives in a scratch directory
with one worker. The volume calculation takes several minutes.

```sh
python -m devtools.benchlab.branch_support volumes.json.gz
python -m devtools.benchlab.branch_areas areas.json.gz
```

Next, [hold the two sections fixed and follow the same walk beyond them](fixed_sections.md).

```{toctree}
:hidden:

branch_measures_protocol
inspect_branch_measures
fixed_sections
```
