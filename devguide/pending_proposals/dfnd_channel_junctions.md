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

**29 December 2026 · Connections below coplanar mouths.** The
[slot and open U comparison](../../docs/content/benchlab/synthetic/slotted_trench/index.md#how-far-below-the-windows-must-the-probe-go)
finds connections within a shallow band in the slot and a deeper
join between the surviving arms of the U. Keep the patch identities,
connecting depths and arm evidence for a later morphology decision.

Stage 5 of the [development plan](../DFND/feature_and_motif_development_plan.md#5-locate-junctions-and-test-which-routes-depend-on-them)
specifies the implementation and acceptance tests for junctions, virtual cuts and alternative routes.

**16 December 2026 · Fixed endpoints.** The [four lanes](../../docs/content/benchlab/synthetic/simple_cubic_lattice/index.md#could-the-probe-bypass-a-blocked-lane)
test virtual cuts within one `Percolating`. For 15 of the 16 masks,
including the empty mask, a verified route avoids the selected lanes.
For the full mask the entire free central plane is removed. Withhold a
route and a missing bypass can instead remain unresolved. The guard in
[test_lattice_lanes.py](../../tests/test_lattice_lanes.py) also rejects
incorrect wall ownership even when total area agrees. These are supplied
cuts.

**16 December 2026 · Bent arms.** The [open U](../DFND/u_sections.md#disjoint-volumes-and-repeated-visits)
holds the same top pair fixed while adding a third opening. The
complete path revisits three layers. The accounting recovers all
volume and wall shares and retains those visits separately.

**16 December 2026 · First connection.** The [withheld-height experiment](../DFND/u_sections.md#finding-the-first-connection-from-the-upper-face)
recovers the U transition in both models and preserves it when
the whole-domain check is deferred. A first connection for a pair
of openings describes one sweep.

**16 December 2026 · Four upper windows.** The [joint sweep](../../docs/content/benchlab/synthetic/simple_cubic_lattice/top_sweep.ipynb)
gains six pairs through four separate lateral passes in the cubic
block. One small change of spacing splits the same observation
into two stages at fine resolution. The [tests](../../tests/test_face_sweep.py)
check every fine partition against spatial clipping and the
individual pair bounds against the two-anchor searches. A shared
merge interval leaves the number and location of junctions open.
Keep #179 partial for general localization.

**16 December 2026 · Transverse sections on the Y.** The
[three graph cuts](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#can-three-transverse-sections-delimit-the-fork)
agree on the distal arms. Both thinned graph cuts omit the origin.
Using a pair of successive sections per arm at each of two spacings
encloses the origin in every reconstruction. The three mean witness
positions still fail the original location test. The free volume
that changes between grids exceeds the effect of the thinning order
in this experiment. The [tests](../../tests/test_y_cut_extent.py)
rebuild the central components and reject crossed mouth identities.
The [common-plane control](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#does-the-fork-move-when-both-cuts-use-the-same-planes)
now removes the order difference on this Y. Both western supports
still require two separate patches to join before a section can
qualify. Keep #179 partial for automatic localization and transfer.
The [checkpoint](../DFND/notebook_laboratory_checkpoint.md#where-to-resume-implementation)
records the measured extent and replay commands.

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

## Individual opening fronts and competing exits (2026-12-07)

The maintainer selected front tracking and a random-walk comparison on the
same saved graphs. The [protocol](../../docs/content/benchlab/synthetic/branched_tube_y/junction_walk_v1/protocol.md)
was fixed in `74b066e` and the inference code in `8714ac7`. Origin, arm
directions and distal anchors enter only after inference. The Y was already
known from the v1 experiment. Its frozen 2.5 Å scale remains the spatial
comparison for individual free witnesses.

Starting at each opening, keep the part of the graph beyond each hop layer
and follow the complete seed sets of the other two mouths. They separate
after layers 18 from the east, 13 from the north and 14 from the west.
The union of the preceding fronts contains the reference-origin region.
Removing the union sends all three distal anchors to their own mouths in
separate components. The union has **17 regions in five disconnected
pieces**. It fails the declared connected-band criterion. On ideal trees
with three equal or unequal arm lengths the same rule recovers the single
junction. The bent channel has two terminal mouths and its separate pocket
has one.

An equal-patch absorbing walk provides a second field. From the origin
the east, north and west exit probabilities are 30.68%, 37.22% and 32.10%.
The most balanced fine region (50) has a free witness 1.067 Å from the
origin. Its entropy exceeds the runner-up by only 0.00026 nats. On the
connected depth groups the maximum moves to group 82, a single region
whose witness lies 0.880 Å from the origin. Both pass the spatial scale on
this Y. In an unequal tree the entropy maximum moves away from the known
junction. A balance maximum therefore needs independent corridor and
wall evidence before being interpreted as a branch. The [walk study under #183](../archive/dfnd_patch_first_passage.md#first-exit-fields-on-the-y-and-bend)
records the coarse-graining error, visit laws and numerical checks.

Stage 5 remains partial. The probes favor their corresponding mouths at
all three distal landmarks, but the available evidence still gives several
disconnected pieces for the bifurcation. Discuss a definition of connected
spatial support before changing the geometric estimator or promoting a public
motif. The [notebook](../../docs/content/benchlab/synthetic/branched_tube_y/first_exit.ipynb)
links the original source geometry, and the [guard](../../tests/test_junction_walk.py)
replays both walks and the front outcomes.

A further graph diagnostic follows from first passage. Suppose every route
from a point inside arm A to either other mouth passes through the same
gateway. Conditional on exiting through B or C, the relative chance of B
is then the gateway's value of `q_B / (q_B + q_C)` everywhere along that
arm. This remains true for arms of unequal length. The [analytic tree
test](../../tests/test_junction_walk.py) checks it at every interior arm
node for lengths 2, 6 and 8. This deduction followed the measured experiment.
Whether a corridor with several entry patches preserves that conditional
ratio closely enough to help identify its junction is an open question under #179.

Under the same single-gateway assumption the difference of the two remote
hop distances also stays constant along arm A. Both shortest routes pass
through the gateway and share the additive distance to it. In the measured
Y the conditional chance of north among the two remote exits is 54.0% at
the eastern distal anchor and 53.7% at the origin. Their north-minus-west
hop differences are −4 and −2. Two landmarks give a comparison, while a
test of a common gateway needs the intervening regions and branch controls.
For a depth group we retain both distance ranges and the fresh grouped-walk
probabilities. [Paired fields and their physical volumes](../../docs/content/benchlab/synthetic/branched_tube_y/profiles.ipynb)

## A connected band on the original graph

The [prospective protocol](../../docs/content/benchlab/synthetic/branched_tube_y/graph_arms_v1/protocol.md)
measures the excess distance through each region for each mouth pair.
At 2.4 Å, region 55 has the smallest worst detour in the Y (one hop).
Removing this region alone leaves routes between mouths. At the first
separating threshold of eight hops the connected band contains 31 of
85 regions (29.255 Å³) and has induced diameter ten hops. It contains
the construction origin, region 20. Its removal leaves 28 regions in the
eastern arm, seven in the northern arm and 18 in the western arm. Each
retains its own full hull support and distal test point. Region 8 remains
alone in a fourth piece touching no mouth. These are all residual pieces.

Appending six steps independently at each eastern exit patch moves the
origin's eastern exit fraction from 30.68% to 22.63%. The original
pairwise detours and band membership are invariant because the added hops
cancel algebraically. The ideal unequal-arm tree places its minimax
detour at the unique join while its equal-exit point moves two steps down
the long arm. The bent channel supplies the two-mouth control. See the
[executed study](../../docs/content/benchlab/synthetic/branched_tube_y/graph_arms.ipynb)
and [replay tests](../../tests/test_channel_mouth_profile.py).

Stage 5 remains partial. This case establishes a connected separator,
with a measured breadth. A more localized graph criterion should report
whether it preserves all terminal supports, the held-out arm assignments
and alternative routes, including components detached by a cut. Compare
it with this band under #179 before interpreting a junction as a public
motif. A chamber with several windows and successive branch points remain
important discriminating controls.

## Walkers seeking an exit from the opposite arms

Under the [strictly increasing distance rule](../../docs/content/benchlab/synthetic/branched_tube_y/outward_walk_v1/protocol.md),
the ideal Y identifies the same branch vertex from every entry. On the
2.4 Å measured Y, the sets of reachable remote mouths classify all three
distal anchors consistently. The shared-side boundary has four different
regions across roots and an empty three-root intersection. On this input
every DFN contact between shared and exclusive regions carries successful
flow for the corresponding exit. On the parallel-passage control a
same-depth contact is present in the DFN and carries zero such flow.
The known origin receives positive incoming mass but zero successful mass
for every entry.

The [follow-up](../evidence/dfnd_outward_walk_plateaus.md) tests the amount
of relaxation a route through the origin needs. From an eastern entry to
a western exit, a single level step suffices. For east-to-north one
decreasing step is necessary. This supports testing connected equal-depth
groups and recording the effect of permitting a bounded retreat. The
observed faces, the strict-entry run and the earlier 31-region separator
remain separate results. [BenchLab data and observed counts](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#can-walks-directed-away-from-one-mouth-find-the-fork)

## The choice of arm from each entrance

On the same Y at 2.4 Å, allow level steps and retain regions that have a
directed path to either remote mouth. From the east, 25 shared regions
lead to 36 western-only and 10 northern-only regions. The six shared
regions with a crossing into either exclusive set are 23, 55, 56, 57, 81
and 83. They form three separate pieces. Removing all six from the
original undirected DFN leaves exactly the full eastern (22 regions),
western (43) and northern (14) mouth components. Among the 64 subsets
of these six, only the full set achieves that separation on all 85 regions.
This tests inclusion-minimality within this boundary. The minimum cut
size over the whole DFN is unknown.

Reorienting from the west gives five shared-side endpoints (45, 53, 55,
68, 69). Reorienting from the north gives only 55. Each boundary separates
the mouths on its own retained graph. On the original graph the western
boundary leaves east and north connected, and removing 55 alone leaves
all three mouths connected. Region **55** is the only site offering an
immediate crossing to either exclusive arm in **every orientation**.
The next region is always 57 for east, 53 for west and 54 for north,
whenever that mouth is a destination.

The three-way arm rule assigns 24 eastern, 13 western and 10 northern
regions. Removing 55 from the 48 regions that survive all prunings leaves
exactly these three connected sets, each containing its own distal anchor.
Region 20, containing the construction origin, commits to the other
horizontal arm from either horizontal entrance and drops out from the north.
Keep stage 5 partial. Compare the connected 31-region detour band, the
six distributed cut endpoints and the single point of route choice when
testing the bypasses on the full graph. A geometric junction motif still
needs the independent spatial and multi-geometry controls specified above.
[BenchLab results and both protocols](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#where-does-a-walker-commit-to-one-arm)

## Comparing arm membership with the other channel measurements

Join the stored directed arm assignments to the unrestricted distances,
first-exit probabilities and disjoint equilibrium volumes by original region
ID. For a northern-arm start, the range of the east-minus-west hop difference
is [5, 5], and the conditional eastern exit fraction spans 44.28–44.32%.
The eastern and western arms have wider ranges for their respective pairs.
The per-arm volumes in Å³ are 30.532 east, 10.795 west and 10.158
north. Region 55 offers both outgoing route choices. Region 50 maximizes
the three-exit entropy and region 20 contains the construction origin.
Preserve all three observations when comparing candidate supports.

After removing 55 on the full graph, shortest east–north paths lengthen
from 26 to 28 hops and west–north paths from 21 to 25. East–west stays at
30. Each pair has shortest bypasses through regions that some prunings
discarded. Region 20 belongs to none of the three shortest-bypass unions.
These results test the effect of removing 55 on the graph. Its spatial
extent remains an open stage 5 decision. [Case tables and complete region sets](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#do-the-three-arms-behave-like-corridors-with-one-gateway)

The [general procedure](../DFND/feature_and_motif_development_plan.md#from-mouth-fields-to-local-junctions)
uses reachable mouth sets, local corridor counts, pairwise bypasses and the two
occupation conventions. Propagating the sets through connected equal-depth
groups reproduces all original Y memberships. For the same four mouths on
ideal trees it distinguishes one four-way join from two successive three-way
joins from every entrance. [Executable graph controls](../../tests/test_channel_mouth_sets.py)

Reproduce the joined Y data from the checkout with
`python -m devtools.benchlab.channel_arm_readouts arm_readouts.json`.

## Four-mouth atomic controls and the spatial extent of the Y

The input geometries and criteria were fixed in `9161077`; the independent
reference and the graph estimator were committed in `429866d` before native
receiving. On each 94-atom lattice the whole-hull checker finds one region
and four distinct openings. Free axial segments and covered occupied
voxels independently establish which corridors remain after cutting the
reference junction boxes. Each native graph recovers the complete inventory.
[Four-arm crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/index.md)
· [Paired junctions](../../docs/content/benchlab/synthetic/paired_channel_junctions/index.md)

For each mouth triple, keep every region minimizing its worst pairwise
detour. Raise the bands by equal amounts over their respective minima.
The first cut separating complete mouths and giving a junction tree
recovers degree four on the crossing (49 wet regions). On the paired
system (52 wet regions), it recovers two degree-three zones, the correct
distal arms, and the internal corridor at +2 and +3 hops. At +4 and +5
the same rule sees a single degree-four junction. The native free witnesses
fit within the 1.25 Å reference boxes for either thinning order. Supporting
tetrahedra extend to 2.5 Å. These observations bound the spatial inference
and demonstrate its scale dependence.

On the earlier Y, thinning the 31-region band in two tie orders yields
connected 7- and 8-region cuts with six regions in common. Both leave
the three independent distal anchors in their own arms. Neither retains
the construction origin, and their farthest free witnesses are 4.445 and
4.635 Å away. Region 55 marks a choice of route and survives both thinnings.
Under downhill walks to the east it receives every northern arrival and
392 of 10,000 western arrivals. Region 20 and region 55 have distinct
uphill fates. Keep the measured route choice and graph cuts available as
experimental results. Review what physical extent a junction should report
before changing the estimator or publishing a motif. The later side-arm,
rejoining-corridor and [chamber-window controls](#one-four-way-graph-with-two-different-central-volumes)
below extend this Y experiment under #179.
[Y spatial comparison](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#how-much-of-the-y-belongs-to-the-fork)
· [Directed trap analysis](../archive/dfnd_patch_first_passage.md#fugitive-walks-and-the-cost-of-escaping-a-trap)

## Can a trapped region still carry traffic between mouths?

On the original undirected Y at 2.4 Å, ask whether a region belongs to
any path between two different mouths that visits each region at most
once. Keep the ocean out of the graph. For each pair, attach a terminal
to the regions touching each named mouth and add one auxiliary edge
between the terminals. A simple path becomes a cycle through that edge.
Its biconnected block gives all the possible intervening regions.
As a separate check, build two internally disjoint paths from each
candidate to the two terminals and verify the joined path edge by edge.
[Original graph](../../docs/content/benchlab/synthetic/branched_tube_y/junction_v1/observations.json)
· [Directed classifications](../../docs/content/benchlab/synthetic/branched_tube_y/fugitive_walk_v1/trap_results.json)

| Mouth pair | Regions on at least one simple path | Among the 14 that fail uphill from every entrance |
| --- | ---: | ---: |
| East–west | 77 | 14 |
| East–north | 70 | 7 |
| West–north | 71 | 11 |

The union covers all 85 regions. The counts refer to the existence of a
path for each region individually. Between 76 and 77 there is both a
direct crossing and the detour 76 → 80 → 79 → 78 → 77. Along the detour
the distances from the east are 2, 3, 4, 4 and 3. The last crossing
explains how 79 can belong to a closed uphill trap and still participate
in through traffic on the undirected graph.

The counts can be replayed with NetworkX in the development environment.

```python
from itertools import combinations
import json
import networkx as nx
from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_walk_study import CASE, SOURCE, SOURCE_SHA, _crossings

raw = _source(SOURCE, SOURCE_SHA)['cases']['branched_tube_y']['graph']
adj, mouths = _graph(*_crossings(raw, raw['components'][0]))
east = json.loads((CASE / 'fugitive_walk_v1/trap_results.json').read_bytes())
trapped = set.intersection(*(set(run['outside_downhill_support'])
                             for run in (east, *east['other_entries'].values())))
for a, b in combinations(sorted(mouths), 2):
    graph = nx.Graph(adj)
    for m in (a, b):
        graph.add_edges_from((-m, v) for v in mouths[m])
    graph.add_edge(-a, -b)
    block, = (s for s in nx.biconnected_components(graph) if {-a, -b} <= s)
    regions = block - {-a, -b}
    print(a, b, len(regions), len(regions & trapped))
```

Use a matched two-mouth control for the next experiment. In the first
geometry a lateral corridor ends at a solid wall. In the second it
rejoins the main passage downstream. Freeze axial witnesses, transverse
sections and atomic walls before measuring DFND. In the blind case,
a probe entering the arm must return through its entrance section. With
the return corridor open, the probe can leave through a second section.
The intended first model has one three-arm junction and one blind tip.
The second has two three-arm junctions joined by alternative passages
that form a circuit. Both have two exterior mouths.
A wide dead end can admit a return through different DFN regions, so a
simple graph path alone cannot certify a closed physical tip. The
independent validator should establish the named passage and separator
in each geometry. Keep the undirected through routes, directed trapping,
and local number of arms as distinct observations when deciding which
spatial junction support to report. The matched atomic controls below now
provide this evidence.

## A blind arm and a return passage with two exterior mouths

The [blind arm](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/index.md)
and [rejoining arm](../../docs/content/benchlab/synthetic/channel_with_rejoining_side_arm/index.md)
share one atomic fixture. Commit `e6de3b9` fixed the geometry, seven named
points, transverse section, cut boxes and graph experiment. Commit `a8630f4`
fixed the four independent reference results before native measurement.
The all-atom checker certifies the full regional and mouth partition.
Whole-plane windows, cut-arm incidence, continuous paths and the winding
about a blocked column establish which local structures that partition contains.

| Open interior gates | Wet regions in the channel | On a simple through route | Distal regions on a through route | Distal access to both mouths |
| --- | ---: | ---: | ---: | --- |
| Left | 55 | 35 | 0/4 | Yes, through the left window |
| Left and right | 59 | 59 | 6/6 | Yes, through either window |
| Neither | 36 | 36 | 0/4 | No. A separate 16-region void contains the distal point. |
| Right | 55 | 34 | 0/6 | Yes, through the right window |

Python and Rust agree on the full DFN graph recorded for each state, the
seven positions and their ownership, both public mouth relationships and
the physical effect of closing the left gate. The synthetic explicit-radii
constructor supplies the same network and result to the feature-registration
routine used by the public molecular entry point. The optional Rust kernel
was built offline from the checked-out source. The
[notebook](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/side_arms.ipynb)
reads both sets of profiles. `tests/test_side_arm_study.py` replays every
available backend. Graph incidence includes all original face and seam edges.

On Ixtlilton, each state ran in a separate process on one CPU, with a
3 GiB address-space cap. Including interpreter startup and output, the
independent references took 27.80–28.95 s with a peak RSS of 24.8 MiB or
less. The strict network, public registration, graph analysis and seven
lookups took 2.05–2.13 s with Python and 2.02–2.04 s with Rust, below
163 MiB peak RSS. These are single runs on the small controls.

In the one-window cases the complement of simple through routes has one
piece. It contains the distal witness and attaches to one through region
(20 regions at 42, or 21 at 16). In both one-window controls the attachment
region contains the corresponding preregistered root point. Its native
witness lies 1.25 Å towards the side arm from that point. This exploratory
check was made after the registered through-route test. When both gates open, all six distal
regions are on through routes, but uphill access to the opposite mouth
fails for every one of them from either entrance. Both unblocked models
keep exactly one public channel and two child mouths. There is no public
motif identifying either the blind tip or the physical circuit. The
competing-exit criterion has only one possible destination at each
entrance. Its three-mouth extent estimator is inapplicable here.

The outstanding decision under #179 is how to verify an interior arm or
return between sections and assign spatial extent. A thin single attachment
works as a candidate on this pair. A wide blind arm can have a single
physical entrance represented by multiple DFN regions. Freeze that control
and a chamber with windows before promoting a candidate or changing a
junction rule. Preserve the independent circuit witness as a separate
check whenever a graph route is interpreted as a physical loop.

## Raising the cut through a wet component

In the bottom-up experiment, every original region incident to a real
mouth is at depth zero. Assign all other regions their fewest interior
crossings to any of those starting regions. Plot depth increasing
downwards. At each blade height retain all regions at or below it,
including every original face or seam crossing whose endpoints are
present. This uses the strict graph at a single probe radius. A sealed
component has undefined ocean depth.

The [notebook and figure](../../docs/content/benchlab/synthetic/channel_with_blind_side_arm/index.md#raising-a-cut-from-the-deepest-region-to-the-mouths)
give two views of the same superlevel components. The dendrogram retains
all tied birth plateaus and simultaneous joins. One column per original
region in the second view gives a count-preserving width at every cut.
Horizontal order is a layout choice. Original contact pairs and their
patch or seam IDs remain recoverable, including alternative passes at
the same height. A new plateau touching only one deeper group is growth
even when another plateau merges groups at the same cut.

The notebook also embeds the same hierarchy as a three-dimensional root
system. Height is minus the hop depth. The two horizontal coordinates
separate descendants, and a movable cutting plane selects an observed
depth. The trunk is the full component at level zero and each tip is a
connected maximum plateau. Retrieve the regions and crossings from the
DFN to locate a group in the molecule or to inspect a return route.

| Gate state | Maximum plateaus in the channel | Deepest level | Exact match to the previously measured off-transit group |
| --- | ---: | ---: | --- |
| Left window | 4 | 15 | 20 of 20 at level 7, joining the trunk at 6 |
| Both windows | 4 | 12 | Every channel region has a through route |
| Neither window | 1 | 9 | Every main-channel region has a through route. The separate distal void has no depth. |
| Right window | 5 | 15 | 21 of 21 at level 6, joining the trunk at 5 |

In the left-only case the deepest plateau contains three of the distal
point's four regions. The fourth enters at 14. A second maximum inside
the side group joins the first at 11. In the right-only case both deepest
free witnesses lie at the opposite capped end, at (−2.5, 5, 0) Å. The
original fixed distal point now lies nearer the right entrance. With the
return open, the group first containing all six distal regions at 8
already contains two peaks. The Y has six birth plateaus and a simultaneous
three-way merge at 6. The bent through-channel has three peaks. Leaf count
alone therefore cannot assign physical tips or junction degree.

`python -m devtools.benchlab.bottom_up_study output.json.gz` reproduces
the result from three hash-checked source records without rerunning a
native engine. The small graph with births at 14 and 12 joins at 8.
The cuts of the Y and bent control reproduce the earlier stored
partitions. The side-arm geometry and fixed distal witness come from
the independent all-atom study. The exact 20- and 21-region equalities
compare two measurements on the same DFN. Stage 5 remains partial.
The [wide-entrance follow-up](#one-broad-window-can-carry-two-disjoint-routes)
tests the depth group when multiple graph routes traverse one physical window.

## One broad window can carry two disjoint routes

The [wide-window study](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/index.md)
fixed the one-atom perturbation, plugged control, crossing lanes, held-out
points and evaluation order in `4a81adc`. Full-hull and upper-box references
were frozen in `49b63f4` before native measurement. The entire section has
one window when open and zero when plugged. Restoring the two gate atoms
isolates the free tip while preserving west–east access. Two region-disjoint
DFN routes cross the single physical window, 23–25–33–31 and 24–34.
Both use seams.

All 63 wet regions lie on simple mouth-to-mouth routes, including the four
distal carriers. Neither uphill orientation lets any of the four reach its
opposite mouth. The transit complement on the thin controls therefore cannot
serve as a general detector for blind arms. Physical connectivity, mouth
assignment, held-out partition and public channel agree for both backends.
In the plugged model the distal component is a 16-region void.

The [public bottom-up tree](dfn_component_analysis_api.md) has peak plateaus
at 14, 11 and 8 hops. Its first group with all distal carriers is at 13
(five regions). A merger at 10 gives 17 regions. At 9 it grows to 24 and
first touches the central trunk landmark. At 7 it contains carriers of
all three trunk landmarks. The first trunk contact is growth in an
existing group. A merger level alone cannot define the physical attachment.
Decide the evidence for a local motif with the maintainer. The later
[four-window control](#one-four-way-graph-with-two-different-central-volumes) tests central enlargement.

## Comparing the spatial extent of the five gate states

The [protocol](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/extent_protocol.md)
was fixed in `2f86f96` before integration. Clip the habitable part of
each original wet tetrahedron to the two sides of the independently
characterized section. Each carrier on these five inputs has one strict
region. Per-region enclosures reconcile with the separate whole-half
integrals, and their two halves with the unsplit integral. Fresh public
Python depth cuts agree with the saved cuts on the graph shared by the
two backends. This experiment reuses the frozen all-atom window
certificates. [Results, bounds and notebook](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/index.md#how-far-does-the-arm-extend)

All five section partitions can be represented with zero volume error by
unions of original regions. The narrow left and narrow right arms have
exact bottom-up cuts at 8 and 7 hops. Their off-transit sets extend
0.072 Å³ below the section in both cases. The return passage has a cut at
7 recovering every distal region and 0.072 Å³ of trunk despite its two
independent windows. For the wide single window the physical partition is
22 distal and 41 trunk regions. No depth cut finds that partition. The
minimum error over cuts containing all tip carriers is 3.526 Å³ at 9.
These are measurements on a known section.

After the volume comparison we listed the original edges across each
exact partition to give future studies explicit target IDs. The one-window
controls have 2 (left narrow), 4 (right narrow) and 6 (wide) crossing
region pairs. Both narrow windows together give 8, and the plugged state
gives 0. Each edge retains its original patch and seam IDs. Counting
physical windows requires their connected apertures. For joint review:
what graph or spatial evidence selects an entrance away from a known
section, and what establishes where the returning passage goes? The
[chamber control](#one-four-way-graph-with-two-different-central-volumes)
has since been measured. The catalogue decision remains open.

To replay the panel, run
`python -m devtools.benchlab.side_arm_extent extent_v1.json.gz`. On
Ixtlilton the five-state run used one CPU, 21.80 s wall time, 21.57 s
user CPU and 157.4 MiB peak RSS, including interpreter startup. The
independent section certificates already existed. Reading the stored
volume intervals in the notebook requires no new integration.

## What the two uphill orientations select

On the saved two-mouth graphs, select regions from which neither
nondecreasing-distance walk can reach its opposite mouth. This retrospective
test uses neither the cut depth nor the registered tip. On the wide arm
the selected set equals the 17-region bottom-up group at 10. It covers
66.96% of the independently integrated distal volume and includes zero
trunk volume. The two-window return supplies a counterexample to using
this criterion to infer blindness. All 22 distal regions in the return
also satisfy it. The bent through-channel has seven such regions.
[Five gate states and the selection expression](../../docs/content/benchlab/synthetic/channel_with_wide_blind_side_arm/index.md#where-does-an-uphill-fugitive-lose-both-exit-routes)

The next control proposed here and [measured below](#one-four-way-graph-with-two-different-central-volumes) pairs the [existing four-arm crossing](../../docs/content/benchlab/synthetic/four_arm_crossing/index.md)
with an enlarged central chamber reached through the same four arms.
Keep the mouths, arms and probe convention fixed. Before running DFND,
register central and neck sections and check the matched four-mouth
connectivity at the starting radius with the all-atom reference. Over a
probe-radius sweep, measure whether the necks close while a connected
central volume still fits the probe, its volume and the radii over which
it survives in **both** systems. A compact crossing may retain a core too.
Select candidate regions from the graph before revealing the central
landmarks and score their spatial support against the reference. Record
junction degree and central enlargement separately. A chamber can itself
join four arms. If the two measured profiles cannot be distinguished
within their bounds, leave the motif decision open for joint review.

## One four-way graph with two different central volumes

The [matched chamber and crossing](../../docs/content/benchlab/synthetic/chamber_with_four_windows/index.md)
change only the radii of the two central cap atoms. The input, eight probe
radii and candidate rule were fixed in `8f32585`. The complete
independent hull and central-volume references were frozen in `6579f89`.
Python and Rust each reproduced the full-hull component and opening counts,
named memberships, central total and component volumes at every cut.
The total and component volume intervals meet the requested width of $10^{-6}$ Å³.

At 0.9375 Å both original simple wet graphs agree edge for edge when
each node is named by its four source atoms. There are 49 nodes, 64 pairs
and the same four sets of terminal regions. This comparison collapses
parallel patches to one adjacency. Distances and equal-neighbor walks on
this graph cannot recover the difference in central volume. The first
qualifying band and both thinning orders select the same four regions,
all inside the central box. They account for 81.33% of the compact
crossing's central volume and 83.28% of the chamber's.

At neck closure (1.25 Å) the compact crossing retains 1.708605 Å³ and
the widened chamber 6.139624 Å³. Both have a connected off-center
remainder at their respective origin-contact radii. After the primary
sweep, whole-central-box bisection narrowed the last fit to within
0.0001 Å of 1.5451 and 1.9312 Å respectively. The last fitting cuts
contain four central components in both cases. Python and Rust
independently locate all four, then zero at the upper endpoints.
The primary experiment counts 16 physical profiles and 32 native runs.
The refinement adds 23 all-atom bisections and eight native endpoint
runs. The notebook reads the recorded intervals and checks their identities.

The comparison supports separate measurements for junction degree,
habitable volume and persistence with probe radius. A chamber may have a
degree-four junction. The matched controls supply a geometric example.
The decision on how to recognize enlargement away from a registered
central section, and on any public motif, remains open under #179.

From the development checkout, send replay outputs to a temporary directory.
The reference requires the validator dependencies. The native sweep also
requires the installed Rust companion alongside the Python backend.

```bash
out=$(mktemp -d)
python -m devtools.benchlab.four_window_chamber_reference "$out/reference.json"
python -m devtools.benchlab.four_window_chamber_reference --extinction "$out/extinction.json"
python -m devtools.benchlab.four_window_chamber_study "$out/dfnd.json.gz"
```

On Ixtlilton the independent eight-cut panel took 254 s in total, including
its reused pilot. The subsequent bisection took 89 s. The final native
sweep and endpoint comparisons took 30.4 s including spatial integration.
All ran sequentially on one CPU. Peak RSS was below 25 MiB for the
reference and 174 MiB for the native driver. The Rust companion used the
current source in `devtools/benchlab/rust_clipping` and was built offline
for the run.

## Finding the closed remnant and measuring the open chamber

The [preregistered selection](../../docs/content/benchlab/synthetic/chamber_with_four_windows/lineage_protocol.md)
in `20eaffe` reserves the reference planes, origin and terminal labels for
evaluation. One previously unmeasured structure shrinks only the upper cap
of the crossing. Ten radii include the original eight and two selected from
the earlier symmetric controls to exercise known fragmentation. The Python
and Rust predictions for all three structures were frozen in `0b225ff`
before computing the asymmetric reference.

Across each adjacent pair of probes a strictly free witness identifies the
unique containing local region on its source tetrahedron. A regression
using the six-atom separated gates exercises both separate and merged
parents on the same four atoms. On the four-window structures a single
one of seven sealed components projects back onto the open junction core.
At all 27 closed cuts (including dry cuts) the selected descendants match
the complete independent set inside the sealed window planes. At 1.25 Å
the asymmetric case has 3.924114 Å³ despite the excluded origin. The
compact and wide cases each yield four central daughters at a later cut.

The open footprint recovers 98.00–98.69% of central space, with zero
excess. The ten strictly nearer regions recover 99.00–99.35%, leaving
0.108298 Å³ in the central box. The five tied regions recover the rest and
admit 0.072198 Å³ of arm space. Omitting the 1.25 Å cut leaves these masks
identical. These three variants share arm placement, neck dimensions and the
same nominal atomic centers. A core/ambiguous-boundary representation and
a transfer test with different neck placement remain for review under #179.
The open footprint alone identifies a remnant in the compact crossing too.
Enlargement, spatial extent and junction degree retain separate evidence.
[Case and executed notebook](../../docs/content/benchlab/synthetic/chamber_with_four_windows/lineage.md)

Replay into private scratch from the development checkout. Predictions need
both DFND backends. Evaluation reuses the two original eight-cut controls.
The fourteen additional hull/box references took 224 s on one CPU. Scoring
the three models took 22 s. Peak RSS was 140 and 162 MiB respectively,
rounded up, on Ixtlilton.

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.chamber_lineage "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/lineage_predictions_v1.json.gz"
python -m devtools.benchlab.chamber_lineage_evaluation "$out/reference.json"
python -m devtools.benchlab.chamber_lineage_evaluation "$out/scores.json" --score "$out/reference.json"
cmp "$out/scores.json" "$case_dir/lineage_scores_v1.json"
```

The two-backend predictions and the spatial scores reproduced byte for byte
in this checkout. The [regression checks](../../tests/test_chamber_lineage.py)
also exercise ambiguous overlaps, a direct jump to a dry cut and the two
local regions on a single carrier in the six-atom control.

## Moving the neck and extending the arm independently

The [paired controls](../../docs/content/benchlab/synthetic/chamber_with_four_windows/neck_controls.md)
use the wide four-window geometry as calibration. The protocol and atoms
were fixed in `f4960c4`. The regional graphs, two profile rules, calibration
profiles, votes and masks for both native backends were frozen in `f58d7d5`
before spatial evaluation. Errors are volumes of habitable probe-center
space at 0.9375 Å. The independent reference resolves the full domain,
central box and each axial section within $10^{-6}$ Å³.

* The moved east neck puts the 2.5–5 Å strip inside the registered
  chamber. The footprint gains its entire 3.870102 Å³. An off-axis
  segment certified at 1.25 Å crosses the former window. The DFN follows
  one enclosed central component at that cut and two at 1.328125 Å.
* Extending the arm preserves the old free space everywhere at the open
  probe. The new overlap integral intersects both tetrahedral meshes in
  that common domain, integrates against every expanded atom and checks
  both volume marginals. The strict selection loses 0.072198 Å³ and gains
  0.108298 Å³ there. Its net volume change conceals 0.180496 Å³ of changed
  membership. All masks exclude the final new terminal layer.
* Direct four-mouth profiles reduce the strict error in the moved
  structure and increase it in the long arm. Relative profiles subtract
  the central footprint's minimum distance to each mouth before sorting.
  They resolve all four hop ties in the moved structure. In the long arm
  they exclude the northern arm tie and leave both eastern central ties
  undecided. The conservative support misses 0.072198 Å³ there. Its
  inclusive version has zero missed and zero excess volume in both
  controls, and zero symmetric-difference volume on the old hull.

The paired result qualifies one prespecified inclusive support on two
structures. The two equal votes are both central. A new shape with competing
inner and outer boundary regions would test the unresolved convention.
Review this with the maintainer under #179 before changing a DFND estimator
or promoting a public `Chamber` motif. The candidate's local enlargement
still requires separate evidence. Stage 5 remains partial.

The [per-arm reader](../../docs/content/benchlab/synthetic/chamber_with_four_windows/neck_comparison.ipynb)
uses three portable files. To reproduce them in private scratch, run the
following commands from the development checkout with both strict backends.
The scoring driver checks the frozen predictions before evaluating the
supplied reference. On Ixtlilton, recording the predictions took 9 s,
independent references 229 s and scoring with the mesh overlay 21 s, on
one CPU. All three peak process sizes were below 170 MiB.

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.neck_control_predictions "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/neck_predictions_v1.json.gz"
python -m devtools.benchlab.neck_control_reference "$out/reference.json.gz"
python -m devtools.benchlab.neck_control_scores "$out/reference.json.gz" "$out/scores.json"
cmp "$out/scores.json" "$case_dir/neck_scores_v1.json"
```

## What does a bent arm do to undecided chamber regions?

The [elbow protocol](../../docs/content/benchlab/synthetic/chamber_with_four_windows/elbow_protocol.md)
fixed two positions for an east-to-north turn on the same lattice before
either prediction. The five original straight-arm exemplars, probe
schedule and policies were frozen. Both strict backends agreed on the
full graph observations and open supports. The prediction archive was
committed before revealing the spatial reference. The earlier straight
predictions and scores also reproduce byte for byte after sharing the
graph and identity checks.

* At 0.9375 Å, the all-atom checker finds one component with four
  distinct exterior patches and a connected chamber with four windows.
  Exact path segments certify passage around both bends. The two
  structures have identical open central free sets because all five
  changed balls miss the central box. At 1.25 and 1.328125 Å the finite
  hulls contain eight or nine sealed components depending on the bend
  position. Cross-radius tracking selects the reference's single central
  component in all four closed cuts.
* Near bend (5 Å). Of four hop ties, two have a strict arm vote from
  their relative mouth distances and both are entirely exterior. The
  other two have equal votes and together occupy 0.072198 Å³ entirely
  inside. Raw mouth distances would admit one exterior tie.
* Far bend (7.5 Å). Both hop ties have equal relative votes and lie
  wholly inside. In both structures excluding the undecided votes misses
  0.072198 Å³ and including them gives zero missed and zero excess
  volume in the independent partition. The upper bounds on these
  zeros are exactly zero.

All four undecided votes have offsets `[-1, 3, 3, 5]` and nearest-class
distances 2 and 2. The four source atoms place the pair of near-bend
regions at the north window, and the far-bend pair at the south window.
The preceding long straight arm had the same profile at the east window.
These controls add evidence across arm layouts for that signature. An
exterior **equal profile vote** remains unobserved. A candidate next
control under #179 is a lateral enlargement immediately outside one
window, with a certified separating plane at closure and a separately
registered open central volume. Keep both policies available for study
and discuss a public change with the maintainer. Stage 5 remains partial.
[BenchLab results and reader](../../docs/content/benchlab/synthetic/chamber_with_four_windows/elbow_controls.md)

To reproduce the two bends, use a private output directory and one worker.
The scorer checks the model, graph, sealed component and digest identities.
On Ixtlilton the two-backend predictions took 8.5 s and the independent
reference took 151 s for both inputs combined. Each process peaked below
170 MiB of resident memory.

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.four_window_elbows "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/elbow_predictions_v1.json.gz"
python -m devtools.benchlab.elbow_evaluation reference "$out/reference.json.gz"
cmp "$out/reference.json.gz" "$case_dir/elbow_reference_v1.json.gz"
python -m devtools.benchlab.elbow_evaluation score "$out/reference.json.gz" "$out/scores.json"
cmp "$out/scores.json" "$case_dir/elbow_scores_v1.json"
```

## Widen one or both flanks just outside the window

The [window expansion controls](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_expansion.md)
hold the long straight arm's hull, atom centers, source atom IDs and distal
mouth fixed. At the first station past the east window, one model makes
a flank atom smaller and the other does the same on both sides. Commit
`1f52b3d` fixes the geometry and protocol. Commit `df87bd4` fixes the
matching Python and Rust observations before any spatial evaluation.

At 0.9375 Å the positive lateral path checks and whole-hull volumes
certify 1.580297 Å³ of new exterior space for one flank and 3.160594 Å³
for both. Every changed exclusion ball misses the central box. The
central accessible set and the unweighted open DFN, matched by source
atoms, coincide with the original long arm's. Four distinct mouths and
four local windows are independently checked. At 1.25 and 1.328125 Å the
full-hull component counts are 7 and 8. At both larger radii the
independent reference and graph lineage locate the same single sealed
central component in each model.

Both treatments repeat two central equal votes with `[-1, 3, 3, 5]`.
Their union adds 0.072198 Å³ of captured volume with exactly zero upper
bound on excess. The initial hop tie on region 37 has 0.036099 Å³
entirely in an arm and receives a strict arm vote from the relative
profile. The treatment alters local volumes with no change in unweighted
connectivity. The question of exterior volume in an equal profile vote
remains open. Stage 5 remains partial and the handoff under #179 proposes
a window-adjacent edit that introduces an exterior wet region or adjacency.

Reproduce with both strict backends and a private temporary output
directory. On one Ixtlilton CPU the prediction, reference and score
took 8.5, 134.9 and 14.9 seconds for both treatments. Each peak process
resident size was below 170 MiB.

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.window_expansion "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/window_expansion_predictions_v1.json.gz"
python -m devtools.benchlab.window_expansion_evaluation reference "$out/reference.json.gz"
cmp "$out/reference.json.gz" "$case_dir/window_expansion_reference_v1.json.gz"
python -m devtools.benchlab.window_expansion_evaluation score "$out/reference.json.gz" "$out/scores.json"
cmp "$out/scores.json" "$case_dir/window_expansion_scores_v1.json"
```

## Add a blind branch just outside the east window

The [blind branch protocol](../../docs/content/benchlab/synthetic/chamber_with_four_windows/blind_flank_protocol.md)
removes the regular atom at (5, 2.5, 0) Å in the long straight arm.
Commit `b4cbd24` fixes the treatment and the scientific tests. Commit
`7916b2a` freezes the matching Python and Rust predictions before
independent volume scoring.

* At 0.9375 Å the checker certifies the lateral centerline and one
  connected free region in the clipped branch box. It measures
  1.289299 Å³ in that box and exactly one boundary patch. The total
  increase outside the central chamber is 3.257946 Å³. The whole hull
  still has four mouths, and the open central accessible set coincides
  with the straight arm's.
* The open regions, pairs of neighboring regions and mouth counts go
  from 57, 84, 4 to 61, 88, 4. Matching by source atoms finds seven
  new wet carriers fully east of the window and twelve new pairs with
  both ends east of it. The deleted atom also changes the tessellation.
  The attachment and blind end map to native regions on carriers east
  of the window. At 1.25 and 1.328125 Å there are seven sealed
  components. The central lineage agrees with the independently
  located component at both radii.
* The two region votes on `[-1, 3, 3, 5]` tie again. They add 0.072198 Å³
  strictly inside the chamber. The third initial hop tie receives a
  strict arm vote and lies entirely outside. Neither branch anchor
  belongs to the three initial ties. Including the two equal votes
  recovers the whole chamber with exact zero excess.

These observations test a change in connectivity outside the window.
The unresolved classification question is whether a different geometry
can put an equal vote wholly or partly outside. A candidate controlled
perturbation moves a passage laterally at the window itself while keeping
an independent closing surface and central volume. Stage 5 and the
decision about public promotion remain open under #179.
[BenchLab results and notebook](../../docs/content/benchlab/synthetic/chamber_with_four_windows/blind_flank.md)

On one Ixtlilton CPU the predictions, reference and scoring took 4.8,
72.0 and 6.4 seconds, with peak RSS below 170 MiB each. Replay from the
checkout with both strict backends and disposable scratch.

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.blind_flank "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/blind_flank_predictions_v1.json.gz"
python -m devtools.benchlab.blind_flank_evaluation reference "$out/reference.json.gz"
cmp "$out/reference.json.gz" "$case_dir/blind_flank_reference_v1.json.gz"
python -m devtools.benchlab.blind_flank_evaluation score "$out/reference.json.gz" "$out/scores.json"
cmp "$out/scores.json" "$case_dir/blind_flank_scores_v1.json"
```

## Offset the aperture in the east window

The [registered offset control](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window_protocol.md)
translates eight atoms by 0.625 Å north. The two structures share the
central box and the 0.9375, 1.328125 and 1.40625 Å schedule. Commit
`0ed385e` freezes the geometry and acceptance checks. Commit `ea5b0d0`
freezes the two-backend predictions before calculating volumes.

* The shifted aperture reaches the original east terminal along the
  registered free path. The old point on the east window is obstructed.
  The center still reaches four distinct hull mouths through four
  distinct central windows. The single free region in the central
  box has 16.379056 Å³, compared with 16.555093 Å³ in the control.
* The offset hull contains two additional enclosed components at
  the open cut. The independent all-atom bounds put each at approximately
  0.000132866 Å³. Both are exterior to the central box because the only
  free region in that box belongs to the four-mouth component. All
  64 DFN witnesses match their independently enumerated open components.
* The full hull contains nine then seven sealed components across the
  two closed cuts, compared with eight and eight in the straight control.
  All four closed cuts have one independently verified region inside
  the sealed central box. The native inventories agree at all six cuts.

The straight case reproduces both equal chamber votes and zero excess
under the inclusive policy. The offset case fails the preregistered
single-component condition, and the estimator does not attempt a
boundary prediction. Its `missing_open_component` status comes from
requiring the whole open hull inventory to be `[4]`. Here it is
`[4, 0, 0]`. The two zero-mouth components are physically certified.
The native graph resolves them correctly.

Review an estimator that starts from the unique four-mouth component
in the offset control and scopes competing closed footprints to its
descendants. Preserve the other voids in the full graph and preserve
ambiguity when the starting component is not unique. Keep the original
calibration and the two tie policies for direct comparison with the
straight control. The offset case has supplied no measurement for an
equal vote. Stage 5 and public promotion remain open under #179.
[BenchLab measurements and notebook](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window.md)

Replay using both strict backends with a private output directory.
On one Ixtlilton CPU the predictions, reference and score stages took
5.8, 105.4 and 24.2 seconds. Each peak RSS was below 170 MiB.

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.offset_window "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/offset_window_predictions_v1.json.gz"
python -m devtools.benchlab.offset_window_evaluation reference "$out/reference.json.gz"
cmp "$out/reference.json.gz" "$case_dir/offset_window_reference_v1.json.gz"
python -m devtools.benchlab.offset_window_evaluation score "$out/reference.json.gz" "$out/scores.json"
cmp "$out/scores.json" "$case_dir/offset_window_scores_v1.json"
```

## Scope the offset-window lineage to its four-mouth component

The [registered follow-up](../../docs/content/benchlab/synthetic/chamber_with_four_windows/component_lineage_protocol.md)
selects the unique four-mouth component and follows its descendants.
Unrelated voids remain in every full graph. The same five controls replay
with the original predictions in both backends. For the displaced window,
the frozen component-scoped prediction selects the independently located
central void at both closed cuts.

The open boundary shows a different failure. All three initial ties have
a strict arm vote in the relative-profile classifier. One region is
wholly within the chamber and contributes 0.121869 Å³. The other two
are wholly exterior. There are no equal relative-profile votes in this
geometry. Both relative policies miss 0.135105 Å³ and include 0.013235 Å³
of exterior volume. The latter portion is already present in the
strict-hop selection before voting. Keeping every initial hop tie
reduces missed volume to 0.013235 Å³ and increases exterior volume to
0.187071 Å³. The two policies expose different costs and neither
recovers the complete independent boundary.

The component lineage is qualified for these inputs. The relative
profile rule fails to transfer the open central boundary to the offset
geometry. Keep the misclassification and the partial overlap from the
strict-hop support visible in subsequent tests. Stage 5 and the public
chamber decision remain open. The [result](../../docs/content/benchlab/synthetic/chamber_with_four_windows/offset_window.md#follow-the-four-mouth-component)
contains the scores and frozen prediction.

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.component_scoped_lineage "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/component_lineage_predictions_v1.json.gz"
python -m devtools.benchlab.component_scoped_evaluation "$out/scores.json"
cmp "$out/scores.json" "$case_dir/component_lineage_scores_v1.json"
```

## Bound the error attainable with whole regions

The [whole-region protocol](../../docs/content/benchlab/synthetic/chamber_with_four_windows/whole_region_limit_protocol.md)
fixes the admissible selection and the error measure. The physical
partition covers the independently checked hull and central box. Two
multi-region carriers in the offset graph are entirely inside the box.
Independent all-atom tetrahedron certificates match both local
regions of each carrier, assign their individual volumes and
reconcile their sums.

Summing the smaller of each region's inside and outside volume gives
the minimum symmetric-difference volume. The straight case attains
zero. The offset case attains 0.026470856824–0.026470856825 Å³ with
one connected union of 18 regions. Relative-profile selection had
0.148339999553–0.148339999554 Å³ of error. The difference comes from
omitting region 4, which is strictly inside. Adding that region
removes 0.121869142728–0.121869142729 Å³ of error.

Regions 3 and 59 have certified positive volumes on both sides of
the boundary. Their carriers cross the south and north box planes,
respectively. Excluding 3 misses 0.013235428412–0.013235428413 Å³
and including 59 adds the same bounded volume outside. Three other
external volumes are bounded above by 10⁻¹² Å³ and have zero lower
bounds. They do not make their optimal inclusion ambiguous.

The result separates the incorrect arm vote from the best attainable
whole-region support. The next estimator study can target the
avoidable part. If recovery below the whole-region bound is required,
it also needs spatial support for parts of local regions. This
diagnostic used the independently defined box. It supplies no public
selection rule. [Volumes and minimizing selection](../../docs/content/benchlab/synthetic/chamber_with_four_windows/whole_region_limit.md)

```bash
out=$(mktemp -d)
case_dir=docs/content/benchlab/synthetic/chamber_with_four_windows
python -m devtools.benchlab.whole_region_limit "$out/limit.json"
cmp "$out/limit.json" "$case_dir/whole_region_limit_v1.json"
```

## Transfer of geometric votes between displaced windows

The [registered protocol](../../docs/content/benchlab/synthetic/chamber_with_four_windows/geometric_votes_protocol.md)
applies witness distances to initial hop ties. One rule weights
transitions by outward-rounded Euclidean displacement. The other
uses exact squared distance to the nearest seed witness. The
relative-profile selection handles ties and unresolved intervals.
The input and protocol were committed at `2f7d5a0` and the Python
and Rust predictions at `d6cc574`, before computing the independent
reference for the held-out south offset.

The physical reference certifies the shifted aperture, four mouths on
the same open component, four distinct central windows and a sealed
central region at both larger radii. Four tiny sealed compartments
coexist with the open component. The closed lineage agrees with the
checked central identities on both larger cuts for all seven cases.

The two distance rules produce the same seven selections. Both
retain the north offset's misclassified interior tie and 0.148340 Å³
total error. They also add an entirely exterior tie of 0.088139 Å³
in the south offset, increasing total error from 0.104584 Å³ to
0.192724 Å³. The five earlier controls all regress. The two rules
fail the registered transfer criterion. The south offset also
misses 0.096362 Å³ where changing the sole initial tie has no effect.
Review the strict-hop support and the evidence carried by a window
crossing before testing another boundary rule. Keep #179 open for
the boundary and public promotion decision. [BenchLab evidence](../../docs/content/benchlab/synthetic/chamber_with_four_windows/geometric_votes.md)

To replay in `MolI_dev@3.14`, use a one-worker Python and Rust build
and an owned output directory.

```bash
python -B -m devtools.benchlab.geometric_votes "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/geometric_votes_predictions_v1.json.gz"
python -B -m devtools.benchlab.geometric_vote_evaluation reference "$out/reference.json.gz"
cmp "$out/reference.json.gz" "$case_dir/geometric_votes_reference_v1.json.gz"
python -B -m devtools.benchlab.geometric_vote_evaluation score "$out/scores.json.gz"
cmp "$out/scores.json.gz" "$case_dir/geometric_votes_scores_v1.json.gz"
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_geometric_votes.py
```

The held-out reference took 80.6 s with 142 MiB peak RSS. Scoring all
seven cases took 66.5 s with 172 MiB peak RSS. Each ran on one CPU on
Ixtlilton. These measurements describe this bounded BenchLab run.
The full CI and support matrix remain outside its qualification.

## Whole-region minimum at the south offset

Use the [registered diagnostic](../../docs/content/benchlab/synthetic/chamber_with_four_windows/south_offset_region_limit_protocol.md)
at 0.9375 Å on the frozen four-mouth component and independent
central-box reference. The 65 regions in that component receive
separate inside and outside volume bounds. Independent checks
allocate the four regions in two split tetrahedra wholly inside
the box. The volume inventory reconciles with the two stored
certificates, including the four separate cavities in the hull.

Region 8 is completely inside and missing from the relative-profile
support. It is two hops from the closest chamber seed and one from
the closest competitor. Adding region 8 recovers 0.088139 Å³ and
changes the error from 0.104584 to 0.016445 Å³. The minimizing
selection has 22 connected regions and attains the sum of the
minimum inside or outside costs for all regions. Region 7 stays
out, missing 0.008223 Å³ on the north side, and region 20 stays in,
including 0.008223 Å³ outside the south face. The new case reproduces
the dominant assignment error observed at the north offset, although
here the excluded interior region never reaches the tie rule.
[BenchLab results](../../docs/content/benchlab/synthetic/chamber_with_four_windows/geometric_votes.md#what-can-whole-regions-recover-at-the-south-offset)

The next boundary criterion should test whether the transitions
that lose permeability as the probe grows distinguish these two
omitted regions from neighboring arm regions. Evaluate both offsets
and the five replay controls before considering a public chamber rule
or finer spatial support. The measured floor is specific to the
registered box and whole-region partition.

```bash
python -B -m devtools.benchlab.whole_region_limit --south-offset "$out/south.json"
cmp "$out/south.json" "$case_dir/south_offset_region_limit_v1.json"
python -B -m pytest --receptor=llm -p no:cacheprovider tests/test_whole_region_limit.py
```

The south-offset run took 26.6 s and 155 MiB peak RSS on one CPU
in `MolI_dev@3.14` on Ixtlilton. This is a bounded BenchLab check
against existing certificates. The original straight and north-offset
command reproduces its saved JSON byte for byte. Full CI and support
qualification retain their own gates.

## Connection loss across probe radii

The [registered sweep](../../docs/content/benchlab/synthetic/chamber_with_four_windows/closing_connections_protocol.md)
uses 255 sampled cuts for the seven cases, reproduced with Python
and Rust on fixed meshes. The target descendants retain their
connection to the chamber at 1.259765625 Å, the same sampled radius
at which their connection to competing seeds is first absent. The
strict interval rule withholds both on that grid. No other excluded
region triggers the subsequent
[registered midpoint refinement](../../docs/content/benchlab/synthetic/chamber_with_four_windows/closing_connections_refinement_protocol.md).

Four additional cuts across the two cases suffice. The chamber and
competing closure intervals become disjoint for both omitted
regions. At the common original endpoint the independent hull
reference finds eight physical components in each system, all
matched to the current strict DFN by their free witnesses and mouth
counts. In both systems the target witnesses share the physical
component of chamber seed descendants, separate from the surviving
competing seed descendants.

The refined rule restores region 4 in the north and region 8 in the
south. The connected selections attain the previous whole-region
minimum in both cases, and the five earlier controls keep their
selections. The independent volumes put the errors at 0.026471 Å³
and 0.016445 Å³, respectively. The candidate has passed the volume
and connectivity comparison on the existing cases. Independent
transfer of the adaptive procedure still requires a new geometry.
The stage and public decision remain open.
[Results and receipts](../../docs/content/benchlab/synthetic/chamber_with_four_windows/closing_connections.md)

The coarse and refined predictions were frozen at `8ac4444`
and `c5a820c` before scoring each stage. Replay with the Python
and Rust backends available in `MolI_dev@3.14`.

```bash
python -B -m devtools.benchlab.closing_connections "$out/sweep.json.gz"
cmp "$out/sweep.json.gz" "$case_dir/closing_connections_predictions_v1.json.gz"
python -B -m devtools.benchlab.closing_connection_refinement "$out/refined.json.gz"
cmp "$out/refined.json.gz" "$case_dir/closing_connections_refined_v1.json.gz"
python -B -m devtools.benchlab.closing_connection_evaluation "$out/scores.json.gz"
cmp "$out/scores.json.gz" "$case_dir/closing_connections_scores_v1.json.gz"
python -B -m devtools.benchlab.closing_connection_evaluation --refined "$out/refined-scores.json.gz"
cmp "$out/refined-scores.json.gz" "$case_dir/closing_connections_refined_scores_v1.json.gz"
python -B -m devtools.benchlab.closing_connection_reference "$out/reference.json.gz"
cmp "$out/reference.json.gz" "$case_dir/closing_connections_reference_v1.json.gz"
```

The original two-backend sweep took 438.4 s and 177 MiB peak RSS,
refinement took 8.6 s and 173 MiB, and the two reference checks took
70.0 s and 171 MiB on one CPU on Ixtlilton. These are bounded
development runs. Full CI and release qualification require their
separate evidence.

## Independent transfer to two opposite displaced windows

The [new BenchLab unit](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/index.md)
moves two opposite aperture rings and changes one west atom radius.
`796af1e` fixes the model and protocol and `d0248ff` freezes the
complete adaptive prediction before the reference. The reference
certifies four open paths and mouths at 0.9375 Å and a sealed central
cavity at both larger probes. Native Python and Rust agree and reproduce
the checked incidence and central identity. No region triggers the
single midpoint refinement, so the 15-region open selection is
identical to the initial support.

The original carrier comparison withholds the volume for partially
selected split tetrahedra. The independently checked local volumes
provide bounds on the shares of four crossing tetrahedra. The
baseline error lies around 0.132451–0.134013 Å³. Adding regions
18, 43 and 45 gives a connected candidate with an error no greater
than about 0.030393 Å³. The sum of individual minimum costs is
bounded below by about 0.028831 Å³, with undecided costs for regions
2 and 3. Each of the three candidate additions has at most
10⁻¹² Å³ outside the box. Both connections and the local free region
disappear in the same sampled interval for each omitted region.
This brackets the events and leaves their order in those intervals
unresolved. The independent transfer has failed at the open boundary.
Use this case when discussing another estimator for regions that
vanish at the tested closure scale.

```bash
python -B -m devtools.benchlab.two_offset_windows "$out/predictions.json.gz"
cmp "$out/predictions.json.gz" "$case_dir/predictions_v1.json.gz"
python -B -m devtools.benchlab.two_offset_window_evaluation "$out/reference.json.gz"
cmp "$out/reference.json.gz" "$case_dir/reference_v1.json.gz"
python -B -m devtools.benchlab.two_offset_window_evaluation --score-reference "$out/reference.json.gz" "$out/carrier_scores.json.gz"
cmp "$out/carrier_scores.json.gz" "$case_dir/carrier_scores_v1.json.gz"
python -B -m devtools.benchlab.two_offset_window_evaluation --bound-crossing --score-reference "$out/reference.json.gz" "$out/bounded_scores.json.gz"
cmp "$out/bounded_scores.json.gz" "$case_dir/bounded_scores_v1.json.gz"
```

The two-backend prediction took 72.8 s and 169 MiB peak RSS. The
independent physical reference took 96.3 s and 143 MiB. The
supplementary bounds took 68.1 s and 163 MiB. Each stage used one
CPU on Ixtlilton. This is fixed-case scientific evidence scoped to
the registered inputs and volumes.

## Local extinction, direct faces and detours in the two-offset chamber

The [targeted protocol](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/event_resolution_protocol.md)
bisects occupancy and both connectivity events for regions 18, 43
and 45 and directly adjacent exterior controls 28, 46 and 47. The
26 additional cuts agree in Python and Rust and reduce each finite
event bracket to 2⁻²⁰ nm. The three omitted regions' connection
and occupancy brackets coincide at that precision. Local independent
Tetrahedron certificates confirm one free descendant at the last
passing cut and complete local exclusion at the upper cut.

The all-atom hull at 1.2112522125 Å confirms exterior region 28
still reaches competing seeds and is separate from the chamber
region. The direct face 18–28 closes in the earlier bracket,
as verified by independent clipping. A surviving path from 18
to a competing seed still reaches it via chamber seed 21.
Blocking chamber seeds disconnects this route. Regions 43 and
45 retain both of their direct face transitions until the narrow
occupancy bracket, with a checked open face at the lower endpoint
and an impermeable face at the upper endpoint. Their measured
two-sided routes do not require a detour.

Keep separate intervals for local fit, direct passages and
reachability. Opposite-seed avoidance distinguishes region 18
as a local descriptor on this case. It provides no separation
for regions 43 and 45. The tests support a boundary study while
these regions still exist and leave the public chamber decision
open. [Event, path and face receipts](../../docs/content/benchlab/synthetic/chamber_with_two_offset_windows/event_resolution.md)

```bash
python -B -m devtools.benchlab.two_offset_events "$out/events.json.gz"
cmp "$out/events.json.gz" "$case_dir/events_v1.json.gz"
python -B -m devtools.benchlab.two_offset_event_reference "$out/event_reference.json.gz"
cmp "$out/event_reference.json.gz" "$case_dir/event_reference_v1.json.gz"
```

Native bisection took 46.7 s and 162 MiB peak RSS. The independent
face, occupancy and hull checks took 62.0 s and 168 MiB, on one
CPU on Ixtlilton.

## Competing closures and region correspondence

The [bounded refinement](../../docs/content/benchlab/synthetic/two_chamber_tube/closure_refinement.md)
resolves both orders for offsets of ±2⁻²⁵ nm by querying the original
mesh at midpoints of the ambiguous interval. The graph rule sees neither
atomic radii nor independent check points. The −2⁻³⁴ nm control remains
indistinguishable from equality at all 28 samples. Both abstain. An
independent check inside the narrowest nonzero interval confirms a
two-mouth split. Across 17 queries the independent reference agrees
on all 306 wet and 56 hull patch witnesses.

The [region transfer](../../docs/content/benchlab/synthetic/separated_gates/region_transfer.md)
uses the existing witness-based inclusion operation before interpreting
the graph. A parent with surviving descendants in several components
is a transition for this probe pair. No surviving descendant means
extinction. Several descendants reaching a single component give a
unique owner. The four gate adjacencies survive projection in the
six-carbon case. In the late tube, 10–12 connects surviving sides,
while 11–15 and 15–12 involve extinction. Two flat mesh rows in that
tube have no wet region. They are retained outside the 18 independent
tetrahedron queries at each radius.

From the checkout, set `out` to task-owned scratch. Reproduce serially
with one numerical thread. The tests compare the scientific records
against the saved receipts and check attribution separately.

```bash
python -B -m devtools.benchlab.closure_refinement_study "$out/refined.json.gz"
python -B -m devtools.benchlab.region_transfer "$out/regions.json.gz"
python -B -m pytest --receptor=llm -p no:cacheprovider -q \
  tests/test_closure_refinement*.py tests/test_region_transfer.py
```

The one-mouth six-carbon input tests region transfer alone. The
combined experiment follows below.

## Two mouths and a split inside one tetrahedron

The [paired tube study](../../docs/content/benchlab/synthetic/two_chamber_tube/buried_split.md)
preserves all original atomic balls and adds four strictly contained
ones. The geometry and expected order were registered in `3a065eb`.
The independent hull and tetrahedron checks in `c3d6a2a` preceded
the [selector](../../devtools/benchlab/split_mouth_search.py) in
`ef697a1`. The selector tracks disjoint initial terminal triangles
by source atom IDs. These triangles identify entrances only. It
never uses the number of atoms in a wet region to assign a side.

The previous search stops at 0.2284375 nm on all four modified meshes.
The new observations agree with the old 16-site tubes at 20, 24, 23
and 28 probes, respectively, for wide throat-first, narrow throat-first,
reverse and simultaneous closure. The last two controls receive no cut.
The all-atom check across 12 start and endpoint queries locates all
265 wet and 44 hull patch witnesses and both fixed local points.

For each selected separation all 23 children return to the same 22
parents directly and through the last connected probe. Each of 42
full-dimensional tetrahedra receives an independent query at both
probes. Two flat rows carry no wet region. Node 7 alone is a separator.
Its four crossings are apportioned two per child. No parent goes
extinct. Merging the children gives exactly the original 26 links
with multiplicities. The 16-site control instead puts the cut across
two links. Use a region's descendants and their terminal ownership
when comparing the partitions. A cut cost in edge counts depends on
the mesh even for this single fixed steric space.

Use one numerical thread and task-owned scratch for the two receipts.

```bash
python -B -m devtools.benchlab.buried_split_reference "$out/reference.json.gz"
python -B -m devtools.benchlab.buried_split "$out/results.json.gz"
python -B -m pytest --receptor=llm -p no:cacheprovider -q \
  tests/test_buried_split*.py tests/test_split_mouth_search.py
```

A repeated or overlapping terminal support cannot use this selector.
The following transfer tests a different aspect of mesh sensitivity.

## Whole-branch cuts on five meshes of the same chamber

The [protocol](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_mesh_protocol.md)
and four single insertions were registered in `60f5d4b` before the new
measurements. The [study](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_mesh.md)
uses 131 original sites and one extra buried site per variant. Exact
containment and an unchanged hull allow the parent validator to check
all five meshes with two topology certificates. The independent
checks cover 377 open wet witnesses, 40 hull patches, 229 selection
witnesses and 25 anchor assignments. The ten launch sums overlap
the earlier independent clipped-volume bounds. At 3/32 nm every
interior has four mouths and one component. At 137/1024 nm each has
nine sealed components. The original walks and graph comparison
reproduce their saved scientific fields.

Each of ten arm comparisons uses one free cut and two constrained
cuts. An independent enumeration matches all thirty capacities. After
removing fixed targets, sum the independent minima over the remaining
components plus direct target crossings. A component touching only
one target stays with it at zero cost. The initial 16-node check
stopped at a 21-node corridor. The final verifier admits up to 24
free nodes per two-sided group and prunes partial assignments only
when their irrevocable crossing count reaches a realizable upper bound.
This affects verification work only. Targets, walks and preferences
are unchanged.

The free cost stays at two. Both classifier proposals fail for both
arms under the registered requirement of a correct, strict choice on
every mesh. For E1, moving the buried north site changes constrained
costs from 3/2 to 2/3 and center-first probabilities from 29.82% to
70.18% for equal nodes and 32.01% to 75.16% for volume starts. In
the latter mesh both rules include E1 incorrectly. For N1 both
east edits reverse the baseline 3/4 cost to 3/2, even though the five
selected N1 tetrahedra still have the same atom IDs. Keep the original
single-network observations as scoped history.

The post-measurement check finds eight co-spherical east sites in the
north pair. Each E1 selection has three tetrahedra. None of the
three atom quadruples is common to both. The spatial subdivision and projected
targets change while steric access stays fixed. It does not establish the size of the effect on
nondegenerate protein coordinates.

Reproduce on one numerical thread with `out` set to disposable scratch.
The checker validates the frozen archive. Tests compare the live
scientific observations with that archive separately from attribution.

```bash
python -B -m devtools.benchlab.branch_mesh "$out/observations.json.gz"
python -B -m devtools.benchlab.branch_mesh_check "$out/checks.json.gz"
python -B -m pytest --receptor=llm -p no:cacheprovider -q \
  tests/test_branch_mesh.py tests/test_branch_attachment.py tests/test_graph_boundaries.py
```

Keep #179 partial. Retain all five meshes as controls for new placement
rules. Separate spatial support assignment from transition weighting
before testing physical crossing measures with [#183](../archive/dfnd_patch_first_passage.md).
Keep the two-offset window test distinct. No change to DFND, public
descriptors or feature registration follows from these failed criteria.

## Free volumes and crossing areas on the same five meshes

The [registration](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_measures_protocol.md)
at `c0d5811` fixes the open and selection radii, comparison boxes,
footprints, two start laws, decision criteria and scope. The
[observations and reader notebook](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_measures.md)
retain both inputs to the scoring decision.

**What the nodes represent.** For the open geometry, all five full
volume bounds intersect the checked parent reference at 37.85865 Å³
(rounded). Each of 25 sums over clipped nodes agrees with the reference
for its box. The 13 split carriers contain 36 distinct local regions.
The five central footprints cover the 12.765 Å³ core and extend an
additional 5.870 to 6.599 Å³ beyond the cube. At most 8.32% of the
free E1 box and 16.96% of the N1 box are missed, rounded. The
unassigned space belongs to wet nodes outside the five projections.
Its presence does not imply a disconnected region or lost volume.

**What crossing area predicts.** Both preparations now put N1 with
the center on all meshes. In E1 the walk is correct only for the
north inner edit. With volume starts the two north edits give
49.75% and 73.40% center-first probability. The cuts put both spans
with the center on every mesh. This is correct for N1 and incorrect
for E1. Agreement across triangulations is insufficient for
placement. No change to DFND or promotion follows.

**Post hoc geometric check.** Removing all finite passages in the
plane at 5 Å leaves the first footprint with the center in both arms.
The sums of both endpoints equal the recorded free and inward cost
bounds at 0.41165 Å² (rounded). Removal at 2.5 Å leaves the span with
the second footprint, at 0.65485 Å² in the east and 0.99008 Å² in the
north. All 20 removals give two components, the expected assignments
and areas inside the independent square tiling bounds. The check
does not establish a unique minimizing surface. The registered
window in the east precedes the narrowest of these two passages.

**Next decision.** Should the reference window be a transition
between chamber and arm shapes, even when another passage is
narrower? Keep that decision separate from finding constrictions.
Before comparing more walks, hold physical absorbing sections fixed
across meshes and separate their effect from changes in the walk.
The present projections move with the triangulation. Test the
displaced windows separately. Keep #179 open for review and retain
the synthetic counterexample. See also the [volume](../archive/dfnd_probe_configurational_weights.md#split-carriers-and-fixed-boxes)
and [walk](../archive/dfnd_patch_first_passage.md#free-crossings-on-the-staggered-chamber)
records.

Reproduce in a scratch directory with one numerical thread and
`out` set as above. Each CLI reads the frozen five-mesh observations
and checks its graph identity before measuring.

```bash
python -B -m devtools.benchlab.branch_support "$out/support.json.gz"
python -B -m devtools.benchlab.branch_areas "$out/areas.json.gz"
python -B -m pytest --receptor=llm -p no:cacheprovider -q \
  tests/test_regional_volumes.py tests/test_branch_support.py \
  tests/test_crossing_area.py tests/test_branch_areas.py
```

## First crossing and later return on the same branch

[Protocol](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections_protocol.md)
at `bf64ea2`, [source](../../devtools/benchlab/fixed_sections.py)
at `179e433` and [BenchLab results](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md).
This follow-up separates the two stopping events. Keep the physical
preparation fixed by using the larger probe's free volume in the first
box. Compare equal starting nodes and the open-probe volume separately.
A plane supplied by the construction is a controlled target. It cannot
establish that the procedure finds a chamber boundary automatically.

For the area walk, stopping on crossing a plane places N1 correctly
in five cases and E1 in one. In E1 the single success moves from
the north inner edit to the east inner edit. The north edits give
57.25% and 66.99% crossing inward with the fixed volume preparation.
Continuing the walk shifts the two values by −7.50 and +6.41
percentage points, enough to reverse the first preference. The east
edits still give 47.45% and 69.99% with fixed sections, despite
identical physical free space and terminal areas. The same direction
of reversal survives the open-volume control and equal-node starts.

The post hoc [north control](../../tests/test_fixed_section_controls.py)
compares the original to both east edits. All six wet regions have
one-to-one carrier identities, unchanged internal passages and matched
launch weights. Each of two regions touching the near plane changes
from two passages to one with the same summed area within bounds.
The area walk preserves the near probability at every node within
the intervals. Equal passage votes change the volume average from
67.57% to 58.56%. For a fixed interior with an absorbing plane, only
the total outgoing conductance **per source to that plane** matters.
Preserving an aggregate exit area cannot ensure the same interior
walk under a change of triangulation.

Retain the throat as a local constriction and the window as a
chamber-to-arm transition. A section can play both roles. Neither
the minimum cost nor the hit preference establishes a window.
See [paired absorption checks](../archive/dfnd_patch_first_passage.md#first-crossing-and-eventual-target).
No public assignment changes. Reproduce on one numerical thread.

```bash
python -B -m devtools.benchlab.fixed_sections "$out/paired.json.gz"
python -B -m pytest --receptor=llm -q -p no:cacheprovider \
  tests/test_fixed_sections.py tests/test_fixed_section_controls.py
```

## What fixes the reference windows?

After the paired walks, the [partition replay](../../tests/test_local_chamber_windows.py)
checked the two candidate sections on each of the east and north
arms, holding west and south at 2.5 Å. These four combinations are
a subset of the original twelve. The test recomputes the cuts on
the archived geometric partitions before consulting the construction
labels. It reuses the frozen volume and section qualifications.

The parent retains its east window at 2.5 Å. The staggered construction
extends the hull north from 5 to 7.5 Å and designates the former
hull plane as the north window. Both staggered variants have identical
centers and hull. Only the two internal north cap radii change, from
0.625 to 0.9375 Å. Both variants preserve four different connected
interiors with the required one-to-one arm attachments. Two survive
the local tests before ranking on the wider geometry, both including
N1. All four survive on the tighter geometry, including all four
possible E1/N1 memberships. [Comparison table](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md#how-much-does-the-reference-tell-us)

The validator establishes feasibility under the specified cuts.
The label identifies the intended construction. These predicates
alone leave alternatives. This does not prove that the complete
geometry cannot distinguish them. Before another estimator, agree
on an observable sign of the transition and a matched control that
moves a downstream constriction while preserving that sign. Keep
unresolved alternatives available for review under #179.

## Matched throat and chamber changes, 2026-12-12

The [section-shape protocol](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_shape_protocol.md)
was frozen in `d24186f` before measuring elongation. Earlier cases
were already known. The two combinations on the longer arm and the
one-sided perturbation test whether a local shape rule transfers.
The [results](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_shape.md)
retain the full candidate lists. Every station is specified relative
to a known axis. The procedure does not locate axes or discover
candidate planes from the graph.

For each square the power diagram gives a single connected patch.
A separate disk subdivision bounds its support strictly inside that
square. For $M_{ij}=\int x^i y^j\,dA$ over the free patch, take
$a=M_{00}M_{20}-M_{10}^2$, $b=M_{00}M_{02}-M_{01}^2$ and
$c=M_{00}M_{11}-M_{10}M_{01}$.
The eigenvalue contrast is $\sqrt{(a-b)^2+4c^2}/(a+b)$.
The area and moment bounds use rational arithmetic with 128-bit
dyadic enclosures for square roots. For exact ties we verify that
quarter turns preserve every disk meeting the support box, keep
the rotated boxes inside the square and miss all omitted obstacles.

All five matched full-hull results agree with independently checked
topology. Each has one wet component with four mouths and one public
channel. The chosen chamber boxes each have one component with four
windows. Across the 56 sections the shape calculation distinguishes
the two local north choices on five meshes and finds a three-way
east tie on each. Moving the transition by changing two cap radii
eliminates the near plane. Tightening the distal throat preserves
all candidate sets in the matched pairs. The innermost tie convention
remains decisive on both pairs.

The one-sided edit moves the prediction by 2.5 Å, although the
window stays at the original plane in the design. The displaced
west control is an exact translation of this patch. Count these as
one failure mechanism. More fundamentally, the original arm has the
same eight projected disks at all three planes. Even a complete
description of a single outline lacks the context to identify the
transition there. Keep elongation as a measured descriptor. Do not
tune a threshold to these examples or use this selector to assign
chamber membership.

The next experiment should compare the two neighborhoods of a
section. Register a physical length scale, an observable and an
abstention rule before scoring. Distinguish upstream expansion from
a repeating arm and test whether an asymmetry confined to one
section can move the predicted boundary. Preserve the same controls
and require transfer to a separate geometry. Review the scientific
interpretation before changing DFND or public registration.

The command below regenerates both independent topology checks per
model. The focused tests replay the sections and native results against
the frozen reference and check the translated support boxes.

```sh
python -m devtools.benchlab.window_shape sections.json.gz
python -m pytest -q tests/test_window_shape.py tests/test_local_chamber_windows.py
```

## Equal lengths on either side, 2026-12-14

The [protocol](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_sides_protocol.md)
was frozen in `33dabcb` and the [measurements](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_sides_v1.json.gz)
in `30551b1` before scoring. The [BenchLab study](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/window_sides.md)
uses known axes and internal layers, with the same 56 planes on the
previous panel. It adds the shifted, tapered and short arms, a uniform
negative control and a new combination with an asymmetric window at
5 Å. The primary length is one probe diameter, fixed in advance.

For each plane, require a single free patch in the square. If its
axis point is blocked, use an exact free patch witness. Check the
two boxes with that same witness. Retain only the connected volume
incident to the witness on each side and report total free volume
separately. The boxes can overlap those of other candidates. Their
volumes cannot be summed to recover a chamber volume.

Of 207 plane and length pairs, 205 have complete support. Source IDs
map to the sorted atoms of each directed box after exclusion of
disjoint balls, translation, axial reflection and coordinate
permutation. The 410 sides require 151 distinct local checks with
identical geometry and witness reused. The tests compare original
and local coordinates in the north and displaced west arms, and
exercise a separate box with disconnected corners. The paired
contrast takes opposite volume endpoints. We report a positive
choice only on strict separation.

At a diameter the registered selector recovers 16 of 24 measured
window labels, or 12 of 16 after dropping the four extra meshes.
The short arm cannot admit the outer box. In the uniform tube all
nine intervals contain zero. The five meshes agree in choice and
have intersecting volume bounds on both arms at all three lengths.
Only one of the four scale-stable choices matches its design.

In the extended chamber the two boxes at 2.5 Å and the inner box
at 5 Å have identical local inputs before and after tightening
the throat at 7.5 Å. The 5 Å outer volume falls from 1.976 to
1.427 Å³, changing the chosen plane from 2.5 to 5 Å. Both designs
put the window at 5 Å. The new transfer selects 5 Å at a diameter
and 2.5 Å at both shorter lengths. Its independent box and hull
have one component and four openings each. The Python DFN and
public result retain one four-mouth channel with 61 local regions.

A retrospective comparison on the previous 21 arm observations
finds no agreement where elongation alone selected a unique plane.
All eleven shared matches depend on an innermost tie convention.
Retain both measurements as descriptors. Neither justifies changes
to chamber membership or to the native public catalogue.

The [membership comparison below](#volume-shared-by-admissible-cuts-2026-12-14)
retains the alternatives and their dependencies.
Reproduce the volume measurements in disposable storage. The
evaluation uses the frozen archive and repeats the transfer check.

```sh
python -m devtools.benchlab.window_sides measured.json.gz
python -m devtools.benchlab.window_side_evaluation checked.json.gz
python -m pytest -q tests/test_window_sides.py tests/test_window_side_evaluation.py
```

## Volume shared by admissible cuts, 2026-12-14

The [registered follow-up](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/cut_membership_protocol.md)
uses the frozen full partition of each hull. We replayed the
attachment checks before combining the positive boxes. Every
assignment retains the center, four disjoint arms and the
corresponding mouth of each arm. Each arm is indexed by its
mouth. The [results and notebook](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/cut_membership.md)
retain the joint choices and the volumes on both sides of each
window. E1W1N2S1 means the first east and west stations, second
north and first south. Only the first north span then belongs
to the chamber along with the central box.

With the four original choices, the east and north spans account
for 6.076 Å³ of variable membership in the tighter model and
6.895 Å³ in the wider one. Local tests retain all four and two
choices respectively. The latter both include the first north
span, leaving 2.770 Å³ variable. Restoring all twelve combinations
also allows the first west and second east spans to change hands.
These supports are conditional on the stations. A regression
keeps just two incompatible assignments and verifies that neither
their union nor their intersection is a realizable choice.

Checked all 20 positive boxes independently across the two
chambers and the single-cut tube. In every mesh used here the
four vertices of each wet tetrahedron belong to one closed box.
Contraction gives connected groups with the original box links
and mouth assignments. Each group volume overlaps the reference,
with a common intersection across the five tighter meshes per
box. Reused the frozen tighter hull and regional integrals after
checking mesh keys, witnesses and connectivity. The two halves
of the control each have 7.962231 Å³ and no variable membership.

The whole-carrier assignment routine rejects a throat crossing a
wet region. The following experiment uses clipped regional volumes
to handle that geometry.

```sh
python -m devtools.benchlab.cut_membership measured.json.gz
python -m pytest -q tests/test_cut_membership.py tests/test_branch_support.py tests/test_local_chamber_windows.py
```

## Dividing one wet region, 2026-12-14

The [protocol](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes_protocol.md)
at `86491f5` fixes the two selected cases, three probes per case and
two meshes per probe. At `c67187a` the 25 starting tests for regional
volumes, both split records and the whole-node cuts passed in 105 s
on one CPU below 205 MiB RSS. The [new comparison](../../devtools/benchlab/throat_volumes.py)
reuses the recorded decisions, including abstention on `reverse`
and `simultaneous`. No plane enters the search. All twelve strict
Python graph keys match. The case [page and notebook](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes.md)
give volumes in Å³. The [archive](../../docs/content/benchlab/synthetic/two_chamber_tube/throat_volumes_v1.json.gz)
keeps rational bounds in nm³ for the received binary64 probes.

For each of 242 wet node observations, the sum of the two clipped
volumes agrees with the whole. For all 36 domains the direct
integral, local sum and reference admit a common value across
meshes for the same physical support. The validator reconstructs
the regions and openings independently. The elementary volume
primitives are shared. The ring coverage and central carrier
checks constrain where any crossing can occur. Only after excluding
a crossing can a witness identify the side of an entire node.
At closure both original exits survive. The upper children 7 and 8
in the 20-site mesh map to starting node 7 directly and through
the lower endpoint. They lead to the left and right rooms respectively.

Each of the 16 candidate cuts gives connected sides with the
original mouths. At 2.15 Å in both cases the modified mesh has a
minimum symmetric difference of 0.03526180 Å³. Either choice
for node 7 is within $2.5\times10^{-34}$ Å³ of the minimum.
The bounds do not resolve an exact tie. The aligned mesh and
both separated meshes have a proved zero. This measures the
representational cost of selecting whole regions for a fixed plane.
[Step 5](../DFND/spatial_characterization_itinerary.md#5-locate-and-review-motifs)
retains the graph baseline for testing automatic localization.

The first study writer rounded a positive lower bound to zero
on a 96-bit fractional grid. Node 13 at the narrow upper probe
on the modified mesh occupies about $2.112\times10^{-30}$ nm³.
The [regression](../../tests/test_throat_volumes.py) protects
the new outward rounding at 160 fractional bits and the writer
stops on loss of a strict sign. A zero still needs a geometric
exclusion. All delivered volume intervals meet the absolute
$10^{-9}$ nm³ request. The largest individual node interval
is narrower than $3.70\times10^{-28}$ Å³. The strict engine and
public results are unchanged.

On Ixtlilton in `MolI_dev@3.14`, one CPU, the CLI took 98.81 s
wall time and 95.89 s user CPU, with peak RSS 166736 KiB. The
following breakdown uses a second instrumented replay (88.00 s
wall, 86.87 s user CPU). RSS is the process reading at function
boundaries and sampled every 0.1 s, including previously allocated
memory. Entries exclude time spent in nested phases.

| Phase across both cases | Wall seconds | Maximum observed RSS (KiB) |
| --- | ---: | ---: |
| Read and check the saved selection | 0.030 | 155996 |
| Build meshes and replay graph queries | 0.762 | 167092 |
| Construct and check the three reference domains per graph | 38.170 | 166956 |
| Allocate volumes and evaluate cuts | 44.741 | 166964 |
| Transfer and measure losses | 2.128 | 167092 |
| Reconcile both meshes | 0.033 | 167092 |

The replay used the imported function. The decompressed records
match byte for byte after accounting for Ackredit recording
`devtools.benchlab.throat_volumes.pair` there and `__main__.pair`
in the CLI run. The retained record is the unmodified CLI output.
The [weight check](../archive/dfnd_probe_configurational_weights.md#two-sides-of-the-same-throat-2026-12-14)
reuses those volumes. The following study extends the measurement
to signed moments.

```sh
python -m devtools.benchlab.throat_volumes measured.json.gz
python -m pytest -q tests/test_throat_volumes.py tests/test_regional_volumes.py tests/test_buried_split_reference.py tests/test_buried_split.py tests/test_cut_membership.py
```

## Signed moments, 2026-12-14

[Spatial step 2](../DFND/spatial_characterization_itinerary.md#2-measure-local-moments)
passed the [controls registered at f61d2ea](../DFND/local_moments_protocol.md).
The [derivation and record](../DFND/local_moments.md) give the
two divergence identities, interval budgets, three versioned
tables, costs and reproduction commands. Faces through an atom
center require care. Even when the radial volume flux vanishes
they can carry nonzero first and second moment contributions.
The analytic hemisphere, octant and signed translation regressions
exercise that distinction.

In the [six-carbon example](../../docs/content/benchlab/synthetic/separated_gates/local_moments.md)
the two halves of B have opposite signed first and mixed moments.
Their sums still cancel when each side has its own wet node.
Interchanging those mixed entries passes a total-volume check
and fails the per-node moment check. All six paired tube settings
have common bounds for the ten physical integrals on each of
the three supports. The independent subdivision tests use both
physical halves and additional local clips of B and the buried
carrier. The primary and subdivision routes have different
precision budgets. No automatic localization follows from this
agreement.

Next compare [centroids, spreads and identifiable directions](../DFND/spatial_characterization_itinerary.md#3-describe-a-region-of-interest).
Keep both the signed contributions and the membership of the
original nodes. The two Y cuts, chamber definition and any public
motif decision remain open.

## Shape on fixed supports, 2026-12-14

The [measurement record](../DFND/shape_measurements.md) distinguishes
variation across five equivalent meshes from the effect of moving the
chamber limits. The [island and arm checks](../../docs/content/benchlab/synthetic/void_with_island/shape.md)
complete spatial step 3. The two island centroids are blocked and all
40 chamber or arm centroids pass the union and clearance checks. The
accepted measurements leave chamber selection and public features
unchanged. Continue with [checked paths on the four-ring tube](../DFND/spatial_characterization_itinerary.md#4-follow-a-corridor).

## First straight and bent paths, 2026-12-14

The [corridor study](../DFND/corridor_paths.md) recovers a straight
route through the same physical throat in two different meshes.
The [bend comparison](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_path.md)
uses both mouth distances to propose a feasible eight-segment route.
After matching endpoints the minimum falls at the same atom as on
the supplied route with 0.92 Å less clearance. Continue with
[transverse refinement](../DFND/corridor_paths.md#next-experiment-under-179).
This leaves step 4 partial. No change to either proposed fork or
public classification follows from these two-terminal controls.

## Fixed-end refinement, 2026-12-14

The [transverse search](../DFND/transverse_centering.md) resolves the
registered square sections and the bend. The [selected 16-segment
route](../../docs/content/benchlab/synthetic/two_chamber_tube/centering.md)
reaches the 2.88645 Å radius bound from the supplied entrance. The
automatic exit witness still caps the original route at 1.76424 Å.
Next bound and select points on the two distinct openings. Keep the
junction question and spatial step 4 open.

## Automatic endpoints and a separating cut, 2026-12-14

The [two opening study](../DFND/automatic_corridor.md) verifies a
2.93295323 Å limit in the 120° bend. The certificate covers the two
complete terminal supports at 1.4 Å. The [standalone reader](../../docs/content/benchlab/synthetic/two_chamber_tube/inspect_openings.ipynb)
checks all 73 separating faces and 6,336 atom–segment distances.
The viewer also shows three supplied Y arms sharing one point.
Automatic junction location and both spatial cuts remain open.
Next register the helix transfer control with both probe sizes and
distinct routes. Keep step 4 partial.

## Helical routes with common endpoints, 2026-12-14

The [transfer study](../DFND/helical_corridor.md) retains one channel
with an interior shortcut at 1.4 Å and a winding path at both radii.
Clipping the nearest-site cells to the hull recovers the short
passage and closes the upper bound on clearance. Both displayed
paths trace to the same opening pair. Preserve route alternatives
within the channel. Next check a circuit with no openings on the
toroidal cavity. Keep spatial step 4 and #179 open.

## A circuit with no exterior opening, 2026-12-14

The [toroidal transfer](../DFND/toroidal_circuit.md) checks physical
winding and its loss in a single void. A change in an internal path
can occur while the family, component count and mouths stay fixed.
The maintainer agreed that one channel can support several routes for
different scientific objectives. Preserve their evidence separately
on the same owner, as recorded in the [conceptual contract](../topography_conceptual_contract.md).
Next check connected transverse apertures and tangent scales on the
four-ring tube, then the bend. Keep #179 and both Y cuts open.

## Connected transverse sections, 2026-12-14

The [section study](../DFND/transverse_apertures.md) recovers the
four-ring throat on both meshes. The bend exposes two risks for
localizing junctions. Counting disconnected patches overstates area,
and the smallest sampled area can move with tangent scale. Use the
connected patch at each station and compare scales before giving
a minimum a physical role. Next test a uniform control, a taper and
the distal throat edit. Keep #179 and both Y cuts open.

## Separating window, throat and outlet, 2026-12-14

The [four straight profiles](../DFND/feature_depth_and_sections.md)
check 132 sections. The taper selects its mouth. The distal edit
leaves the registered window and outlet unchanged while reducing the
intervening layer area. Shifting the grid gives two competing
minima. Keep separate window and throat roles and preserve ties.
Continue with disjoint volume and wall support and both Y cuts under
#179. Carry the public ownership check through each experiment.

## Shared arrangements and ambiguous boundaries, 2026-12-21

The [boundary-alternative study](../DFND/boundary_alternatives.md)
compares all tied graph frontiers on one physical arrangement per probe.
At 2.4 Å both graph thinning orders give the same anchored central
extent while leaving a pair of mouths together. The previously verified
first band separates the three arms. At 2.35 Å the tied choices separate
the arms but disagree on central extent. The wide and offset windows
test patch identity and station admission. The wall passes share a
full-height patch with an interior bypass. Their independent cap
continues to distinguish the lower apertures.

## Direct attachment and core witness, 2026-12-21

The [terminal incidence study](../DFND/terminal_incidence.md) transfers
the arm check to both unequal forks and to both staggered chamber
variants. Each unequal fork admits two spatial supports. The local
window tests narrow the alternatives only in the wider chamber. At
2.35 Å in the Y, three small regions contact all three arms and include
the graph witness, yet exclude the construction center. The criterion
qualifies direct attachments. Selection still needs independent
physical localization and typed containment evidence under #37 and #38.

## Geometry of approaching corridors, 2026-12-21

The [corridor geometry study](../DFND/corridor_core_localization.md)
recovers the construction center within 1 Å in both Y captures and at
the construction coordinates in both unequal-fork controls. Its cuts
delimit pieces that contain the corresponding fit and the independent
center, with distinct extents on the same probe. The dogleg retains the
original three-arm topology and gives unresolved center localization.
Follow curved approaches and compare extent stability before review of
a public child feature under #37 and #38.

## Turning through a bent arm and measuring fixed cuts, 2026-12-21

The [turning-route study](../DFND/turning_routes.md) recovers the
nominal west dogleg, the reserved north dogleg and the west dogleg
at its larger probe, all within the independent reference voxel.
The Y at 2.35 Å favors the existing centered corridor fit.
Both doglegs have four distinct valid nominal extents. At the larger
west probe the two fixed near cuts survive and the two fixed far
cuts lose the selected west section. Recomputed cuts preserve the
three mouths. Stage 5 remains partial. Compare route support against
local wall evidence and check transfer to a reserved returning or
blind arm before selecting an extent or registering containment.

## Bounded acceptance on the existing panel, 2026-12-21

The [junction decision](../DFND/junction_decision.md) qualifies a
single three-mouth junction on five registered captures. Every
accepted cut has direct arm incidence and the cuts share one
connected common extent in each capture. In the other five
controls, the native evidence distinguishes a crossing, paired
forks, a blind attachment, a verified returning bypass and the
matched bend. The paired and side-arm controls retain unresolved
physical extent or root localization. Keep #179 partial for those
deliveries. The bounded three-mouth result can be reviewed as a
motif on its parent in stage 6.

## Inferred cuts for a straight connector, 2026-12-21

The [matched physical study](../DFND/inferred_junction_boundaries.md)
locates the construction centers and separates the original arms,
the two junctions and their straight connector. The broad graph band
still merges the pair at four hops. The refined section replay preserves
four valid physical extents and the rejected narrow cut. On the paired
system the first valid sampled offset assigns 1.102683 Å³ to different
roles from the reference, compared with 3.671294 Å³ for the retained
whole-region assignment. The matched crossing keeps a single junction.
The next stage 5 acceptance test localizes roots on the blind and
returning arm controls.

## Inferred side roots and stage 5 acceptance, 2026-12-21

The [side-root replay](../DFND/inferred_side_roots.md) recovers the
one- and two-attachment states, including the opposite root after
filling one window. With both windows filled the distal volume remains
enclosed on its own. At the selected aperture plane the measured
side piece contains the independent reference with at most
0.131 Å³ of excess on these controls. The matched bend abstains.
The [acceptance record](../DFND/notebook_laboratory_checkpoint.md#stage-5-evidence-and-remaining-decisions)
completes stage 5 for the declared static panel. Keep this report
for follow-up on scope transfer and stage 6 public interpretation.

## Parent evaluation of supplied three-mouth cuts, 2026-12-21

The [first public delivery](../DFND/public_junction_evaluation.md)
checks the center and cut triples from a registered three-mouth
`Channel`. It keeps the original mouths, physical arm incidence,
alternative extents and their common and disputed support. The live
replays cover both Y probes and the three doglegs. The proposal
generators, paired and crossing results and side-arm roots stay in
the open issue alongside the public catalogue review.

## Inferred Channel motifs from a public parent, 2026-12-21

The [public motif query](../DFND/public_channel_motifs.md) generates
wall and turning-route candidates and verifies the resulting pieces.
The public panel includes the four-mouth crossing, a straight linked
pair, and the one- and two-attachment side arms. For the matched
bend and fully closed side branch it returns the unresolved reason.
The catalogue presents these results as on-demand motifs of the
captured Channel. Keep #179 for geometric transfer and any independently
supported feature registration.

## Read the depth cores and saddles from the parent, 2026-12-21

The [public depth motif query](../DFND/tube_core_fields.md#registered-depth-motifs)
recovers the plateau on both meshes of the tube and the two parallel
passes at the blind arm's tied depth join. Regions, original mouths
and crossings resolve on the captured result. Retain the distinct
capacity and wall-continuity checks for their corresponding motifs.

## Sampled capacity cores on the public parent, 2026-12-21

The [two-mesh public replay](../DFND/tube_core_fields.md#registered-capacity-motifs-and-interior-joins)
records two sampled capacity cores, their separate exterior access
and the interior join. The smaller passing cut retains a finite
witness route. Further localization of a limiting throat requires
its own geometric evidence.

## Surface passes on the registered parent, 2026-12-21

The [public replay](../DFND/surface_wall_sweep.md#registered-parent-query)
recovers the two tied first passes on the symmetric wall and the
earlier single pass on the shifted row. The detached control retains
finite communication and certifies wall-layer separation at 0.5 Å.
The catalogue keeps these as results on the parent. Raised and
overhanging walls retain their own geometric transfer checks.

## Contraction beyond a fixed chamber, 2026-12-27

The [reserved comparison](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_transition.md)
separates the 5 Å interior rival from the 12.5 Å transition when
the next constriction narrows. Reopening the passage outside the same
box removes that signal. The [guard](../../tests/test_window_transition.py)
checks the identical section geometry, four outlet assignments,
15.38131 Å³ of disputed space, both public backends and the sampling
tie at half a step. The [interval follow-up](../../docs/content/benchlab/synthetic/chamber_with_four_windows/window_localization.md)
recovers 52 positions at each of three offsets while preserving both
repeated patterns and the reopening abstention. See the
[arc and interval controls](../../tests/test_window_localization.py).
Retain both extents on the parent.

## Staggered wall transfer, 2026-12-27

In the [two-plane experiment](../../docs/content/benchlab/synthetic/chamber_with_four_windows/staggered_window.md)
all six search intervals contain the independent area minimum and
exclude the two positions of tightest axial fit. The [guard](../../tests/test_staggered_window.py)
checks each of four public extents against its own reference volume
in both arms and both strict backends. The four original outlets
survive every choice. Keep the direction of narrowing as a proposed
arm descriptor pending review. For wider admission under
[#38](https://git.uibcdf.org/MolI/topomt/issues/38), check a
uniquely supported extent and replay these competing alternatives.

## One limiting passage and three rooms, 2026-12-27

The [reserved tubes](../../docs/content/benchlab/synthetic/two_chamber_tube/rectangular_throats.md)
verify asymmetric containment on the single-throat control. The
[guard](../../tests/test_rectangular_throats.py) checks the two
distinct child IDs, shared portal, independent volumes and wall
assignments. The two four-ring controls retain a middle measurement
on the parent even when the tightest throat is unique. The public
queries on both staggered arms reproduced the original four alternatives
with both backends. The [incidence review](../DFND/registered_axial_chambers.md#registering-the-complete-chain)
under [#38](https://git.uibcdf.org/MolI/topomt/issues/38) now covers
axial registration. The general nonaxial boundary remains open.

## Four rooms and two simultaneous closures, 2026-12-27

The [joint axial measurement](../DFND/public_axial_capacity.md#ordered-rooms-at-the-captured-probe)
keeps two interior rooms distinct even though both lack an exterior
opening. The [four-room study](../../docs/content/benchlab/synthetic/two_chamber_tube/axial_chain.md)
and [regressions](../../tests/test_axial_chamber_chain.py) check their
common portal, orientation, conservation by region and the two equal
closure radii against the all-atom reference. Explicit registration
in `76c661cf` adds a single containment with both oriented portals for
each interior child. The [per-room tests](../../tests/test_serial_chamber_geometry.py)
recover the parent areas and occupancy on both meshes. Retain the
staggered arms as counterexamples to automatic admission from a local
throat or from exterior incidence alone.

## Direction and scale of a change in crossing area, 2026-12-27

The [protocol](../../docs/content/benchlab/synthetic/chamber_with_four_windows/arm_area_protocol.md)
and [independent reference](../../devtools/benchlab/arm_area_reference.py)
preceded the [public readback](../../tests/test_arm_area_readback.py).
All 32 connected areas overlap the four-disk reference. Both strict
backends preserve every outlet assignment and the captured graphs.
The normal reversal and travel reversal controls test different
invariants. The [results](../../docs/content/benchlab/synthetic/chamber_with_four_windows/arm_area.md)
agree with all six previous searches across adjacent windows. At
shorter steps both arms also exhibit minima at 5 and 12.5 Å. Use
contraction to describe a sequence of measured crossings. Keep
the four alternatives and the disputed volume on the parent.
General junction localization and nonaxial child admission remain
open.

## Selective closures on 28 December 2026

In the [two depressions](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions.md)
the full vertical divider has one portal. Intersecting it with
the higher ceiling gives two low passes between the same parts
and another crossing above them. Apply any restriction to the
individual incidences before merging parallel edges. Keep the
original opening as a destination outside the finite network.
Otherwise a return through the ocean could appear to bypass a cut.

The [checkpoint](../DFND/notebook_laboratory_checkpoint.md#28-december-2026-competing-routes)
records all 33 masks and the independent extent checks. Seven
separating examples retain an exit from each side. A split does
not establish a confined child. The reserved controls compare
terminal and lateral attachments before any change of registration.
General junction detection and the hierarchy decision remain open.

## Terminal recess on 28 December 2026

The [terminal control](../../docs/content/benchlab/synthetic/trench_and_recess/index.md)
gives the opposite escape outcome to the shelf. Six supplied
sections across two probes leave a connected distal region with
no route to the original opening. All three positions share that
role at each radius. Only one has the smallest free area in this
set. The [regression](../../tests/test_terminal_entrance.py)
rejects a second portal or an exit on the proposed interior and
checks the changes of area on the shared atoms.

## Lateral entrance on 29 December 2026

The [side attachment](../../docs/content/benchlab/synthetic/trench_and_recess/lateral.md)
also leaves no distal escape under the six cuts. Both ends of the
exposed course still have vertical access to the same physical
opening. Requiring a turn from either end distinguishes the two
attachments without using node order or registering a separate
Groove. The comparison is conditional on the chosen course and
cannot select a dominant feature.

## Larger interior on 29 December 2026

The [size control](../../docs/content/benchlab/synthetic/trench_and_recess/larger_terminal.md)
preserves the three entrance alternatives, the original opening and
the escape split in all six open partitions. The recess now supplies
nearly half the curved wall at the smallest probe. The exposed side
still has more volume and wall area at every cut.

## Two equivalent entrances on 29 December 2026

The [paired control](../../docs/content/benchlab/synthetic/trench_and_recess/paired.md)
retains both ends. In all 12 open partitions the opposite recess
remains on the course side. The middle slab and two disjoint ends
recover the parent wall area per atom. One exterior opening serves
both candidates. Closure gives two separate enclosed parents. The
[four-control review](../DFND/wet_morphology_hierarchy.md#decision-after-the-four-trench-controls)
retains equivalent interpretations and the tested alternative extents.

## Six independent exits on 29 December 2026

On the [slotted trench](../../docs/content/benchlab/synthetic/slotted_trench/index.md),
the strictly accessible interior stays connected as the hull opening
splits into six. Each lateral route reaches a different patch.
This control complements the paired entrances, where the distinction
occurs inside the hull. Same-face openings alone do not locate a
branch point or establish a tube crossing the system. Keep #179
partial and preserve the physical exits when evaluating any grouping.
