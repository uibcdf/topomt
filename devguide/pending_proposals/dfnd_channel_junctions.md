---
summary: Test whether per-opening distances and connected layers can localize channel junctions and their arms.
issue: https://git.uibcdf.org/MolI/topomt/issues/179
status: partial
opened: 2026-12-06
closed:
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard: tests/test_junction_study.py::test_frozen_hop_estimate_misses_the_y_and_preserves_the_bend
normative:
blocked_by: []
supersedes: []
---

# Locating a junction and counting its arms

Stage 5 of the [development plan](../DFND/feature_and_motif_development_plan.md#5-locate-junctions-and-test-which-routes-depend-on-them)
specifies the implementation and acceptance tests for junctions, virtual cuts and alternative routes.

## What

For a single finite wet component, locate the region where distinct corridors
meet. Its **degree** counts the arms incident there. Each arm may reach an exterior
opening, another junction or a blind end. Four mouths can occur in a single
four-way crossing, in two joined three-way junctions or around a chamber with
four windows. Those geometries justify different descriptions in `Topography`.

## How

1. Identify each connected opening on the declared hull and seed its incident
   `shared_faces` regions. Compute $d_i(v)$, the minimum number of interior
   transitions from region $v$ to opening $i$. Retain ties, including a region
   incident to several openings. A common exterior node would create shortcuts.
2. For each field, group connected regions at equal distance. Record how the
   resulting groups meet, retaining the supporting regions and shared patches.
   These layers can approximate cross-sections along a tube. They may bend,
   split or spread across a chamber. Hops depend on the mesh. A distance in Å
   needs a separately defined, traversable path and length.
3. Compare the layers from different openings. Around a candidate junction,
   count locally separate corridors that continue across a surrounding band.
   Record the band's physical scale, each arm's support, its destination and
   its lateral walls. Check whether the interpretation survives a range of band
   widths. A broad chamber or two close junctions may remain unresolved at the
   available scale. Retain cycles and routes that rejoin farther away.

Two [route measurements](../DFND/component_motifs.md#where-are-the-exits-and-which-paths-depend-on-a-throat)
can characterize the arms once located. Blocking a complete section tests which
destinations depend on that arm. Comparing paths between fixed anchors at
several radii can expose a shorter route through another arm.

The mathematical analogue for contracting each connected component of a
level set is a Reeb graph. The proposed discrete construction uses a field
whose distances and resolution must be evaluated on the DFN. [De Silva, Munch and Patel, *Categorified Reeb Graphs*](https://arxiv.org/abs/1501.04147)

## Why

In an ideal three-terminal tree the three pairwise paths meet at the junction
even when the arms differ in length. Distance to the *nearest* mouth loses this
information. A short side arm puts the junction near the exterior, while a
uniform two-ended tube has a deepest band halfway along its length. The current
native `branched` flag counts exterior links. The local
[skeleton](../../topomt/dfnd/centerline.py) already draws paths between openings
for inspection. Neither observation localizes a physically supported junction.

## What was refuted

The degree of a raw tetrahedral graph node depends on the tessellation. A loop
of adjacent nodes can occur within a contractible chamber. The
[toroidal control](../../docs/content/benchlab/synthetic/toroidal_void/index.md)
provides a stronger reference for a loop claim: at 0.53 Å a free polygon winds
around a blocked axis. At 1.4 Å winding around that same axis is obstructed.
The component carrying the verified circuit is enclosed. A `Void` can therefore
have internal loop structure even with zero exterior openings.

## Scope and exclusions

Use the [three-arm tube](../../docs/content/benchlab/synthetic/branched_tube_y/index.md)
at 2.4 Å first. The reference gives one component, three openings and a free
segment from the origin to each. Reserve the origin and these segments for
evaluation. The [bent tube](../../docs/content/benchlab/synthetic/curved_tube_120/index.md)
at 1.4 Å supplies a through-channel with an obstructed direct chord. In the
[six-atom control](../../docs/content/benchlab/synthetic/separated_gates/index.md)
the fields must respect two disconnected regions in the same cell at 1.4 Å.

## Acceptance criteria

Declare the location tolerance and scale before evaluating the inferred Y
junction. Recover a localized degree-three region that meets the three known
arms, and avoid a spurious junction along the bent passage. Record which
openings belong to each component. Before claiming general degree or blind-end
detection, freeze controls for unequal arm lengths, a four-way crossing versus
two Y junctions, a blind side arm and a chamber with windows. Report any
unresolved pair or scale. A branch region remains a native motif candidate
until its support, identity and any public relation have been reviewed.
[DFN resources and related studies](../DFND/component_motifs.md)

## Frozen Y localization experiment (2026-12-07)

The [protocol](../../docs/content/benchlab/synthetic/branched_tube_y/junction_v1/protocol.json)
was frozen in `2b772a4`, the independent certificates in `9e5fd7c`
and the hop estimator in `c3edf07`, before the native observation. The
estimator sees the finite strict graph, its opening patches and a free
probe position for each local region. The construction origin, three
free arm paths and distal test positions are held out for evaluation.

At 2.4 Å the independent all-atom checker covers three separating
half-planes inside the true hull and outside a cube of half-width 4 Å
around the construction origin. All 245 triangular pieces are covered.
The east, north and west terminal corridors are therefore separate
outside that cube. Each still has a clear segment to the origin, and
each associated opening lies beyond the 7 Å cube. This establishes a
reference neighborhood for the union of the three routes. Its geometry
allows a range of possible branch positions.

Both strict backends produce the same 85-region component with all three
openings. The region containing the origin has 16, 13 and 15 hops to
east, north and west. Region 55 alone minimizes the sum at 18, 8 and 13.
Its free position lies on the face shared with region 53, **4.445 Å**
from the construction origin. The registered tolerance was **2.5 Å**.
At all four cube sizes, three graph groups reach distinct openings.
Only the eastern distal test position stays in its matched outer arm
at every size. A strictly free point on the east–north half-plane
prevents the same cover from certifying separation around this center.
An actual bypass would need an entire free route. In the bent control
at 1.4 Å the verified path crosses each cube twice, with two arms in the
channel and one opening on a separate pocket. The [BenchLab notebook](../../docs/content/benchlab/synthetic/branched_tube_y/junction.ipynb)
and its [saved results](../../docs/content/benchlab/synthetic/branched_tube_y/junction_v1/observations.json)
retain both cases.

**Decision pending under #179.** The v1 estimator misses its localization
criterion. How much of that error comes from choosing the region by hops
and how much from representing it by one point remains open. A diagnostic
for discussion is to bound the distance from the reference origin to the
*whole accessible support* of the preferred region before choosing another
metric. Preserve the original thresholds and outcomes when comparing a
successor. Stage 5 remains partial. There is no public junction motif from
this experiment.
