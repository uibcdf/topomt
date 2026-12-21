# Three-arm tube junction

Does DFND keep all three arms of a junction connected while distinguishing
other regions on the sampled wall? The catalog input uses 88 argon atoms of
radius 1.88 Å. The three nominal arms extend 11 Å from the origin, along
$+x$, $-x$ and $+y$. The surface sampling uses a nominal tube radius of 5 Å.
{download}`Frozen catalog PDB <../../../../../topomt/data/synthetic/branched_tube_y.pdb>`.

| Probe radius (Å) | Free regions in the center hull | Hull openings | Public DFND |
| ---: | ---: | ---: | --- |
| 1.4 | 7 | 9 | One three-mouth `Channel` and six one-mouth `Pocket` features |
| 2.4 | 1 | 3 | One three-mouth `Channel` |

For each probe, the checker identifies a strict free segment from the origin
to each of the three end openings. The complete partition shows that those
openings all belong to the same region. At 1.4 Å it also finds six disjoint
one-mouth regions. Their absence at 2.4 Å is part of the physical reference
for the larger probe.

The [system notebook](system.ipynb) shows the end witnesses and the other
region representatives. The [DFND notebook](dfnd.ipynb) checks the nine
openings at 1.4 Å and their assignment to the channel and pockets. At 2.4 Å
it verifies that the three remaining mouths have the same parent channel.
{download}`Reference summary <reference_v1.json>`.

```{figure} reference_arms.png
:alt: Three separate lines connect the common center to the west, north and east openings through translucent atoms.
:width: 620px

The three reference arms at 2.4 Å in MolSysViewer. Each line runs
from the supplied junction at the origin to one opening. The colors
distinguish branches. All three lines have the same drawing width.
Compare the [automatic two-mouth route](../two_chamber_tube/opening_points.md).
```

## Which three mouths belong to the channel?

At 1.4 Å, counting all the mouths in `Topography` gives nine. Six belong
to separate pockets. Start with the channel ID to find the three exits
that a probe inside the channel can reach. The table follows the same
three ends as the probe grows. We matched each end to the free part of
the hull reached by its straight line in the figure.

| Probe (Å) | East (+x) | West (−x) | North (+y) | Local regions in the channel |
| ---: | --- | --- | --- | ---: |
| 1.4 | `MOU-7` | `MOU-8` | `MOU-9` | 112 |
| 2.4 | `MOU-1` | `MOU-2` | `MOU-3` | 85 |

Feature IDs belong to a single result. At 1.4 Å, `MOU-1` belongs to
a pocket. At 2.4 Å, it marks the east end of the channel.

## Is the nearest exit the most likely one?

Imagine starting a walker in local region 83 of the 1.4 Å result.
At each step the walker chooses uniformly among the free crossings.
The walk ends the first time it crosses the hull.

```python
import topomt as tpm

topo = tpm.get_topography(
    str(tpm.demo['synthetic']['branched_tube_y.pdb']),
    method='dfnd',
    probe_radius=tpm.pyunitwizard.quantity(1.4, 'angstroms'),
    connectivity_policy='shared_faces',
    dry_adjacency='positive_area',
)
(channel,) = topo.get_features(by='type', value='channel')
profile = topo.get_channel_mouth_profile(channel.feature_id)
for mouth, route in profile['regions'][83]['mouths'].items():
    print(mouth, route['distance_hops'], round(route['first_exit_probability'], 5))
```

| End | Fewest interior crossings | Probability of first exit |
| --- | ---: | ---: |
| North | 9 | 0.35413 |
| West | 10 | 0.41834 |
| East | 19 | 0.22753 |

**North is closest. West is the most likely first exit.** The shortest
path counts the fewest interior crossings needed to reach a region
touching a mouth. The probability includes all possible walks, even
those that return to the same region many times.

At 1.4 Å, 107 regions have a unique nearest mouth. In 12 of them the
most likely first exit is another mouth. At 2.4 Å this happens in 5 of
82 regions with a unique nearest mouth. Each region counts once regardless
of its volume. These probabilities describe the specified walk on the
graph. Predicting ligand motion would require a physical model.

The independent geometry check assigns the exits. A separate calculation
on the same graph checks all 591 region–mouth pairs across the two probes.
{download}`Download the two results with their region profiles and exit assignments <../artifacts/wet_y_baseline_v1.json.gz>`.

## Can DFND locate the junction from its three openings?

At 2.4 Å the strict DFN correctly puts the east, north and west ends in
one channel. A second experiment hid the construction origin and the
three known paths. From each opening we counted the fewest transitions
through permeable face patches or coplanar seams to every local region.
We took the region minimizing the sum of the three hop counts and used
its recorded free probe position as the predicted junction. The location
tolerance, **2.5 Å from the construction origin**, was fixed in advance.

| Position in the finite graph | East (hops) | North (hops) | West (hops) | Sum |
| --- | ---: | ---: | ---: | ---: |
| Region containing the reference origin | 16 | 13 | 15 | 44 |
| Region minimizing the sum | 18 | 8 | 13 | 39 |

The minimum is unique. Its probe position is at approximately
$(−2.524, 3.632, 0.439)$ Å, **4.445 Å from the origin**. A probe fits
there and reaches all three ends. The hop criterion favors this point
over the reference region. Its witness lies on a face shared by two
local regions. A region also contains other possible probe positions.

```{figure} junction_v1/junction_positions.png
:alt: Plan views of the Y and bent channel, showing the inferred points, independent paths and openings, and cubes of half-widths four and six angstroms.
:width: 92%

Gray points are free-region witnesses. The two squares project the first
pair of measurement cubes onto the $xy$ plane. All membership and distance
checks use three coordinates.
```

**Counting arms is an easier test.** Around the inferred point, cuts at
cube half-widths of 4, 5, 6 and 7 Å each leave three graph groups that reach
distinct openings. We also tested positions 90% of the way down the three
known paths. Only the eastern position's region stays in its own outer arm
on every cut. For example, the western position is 7.47 Å from the
inferred center in the cube metric, but its region witness is only 6.69 Å
away. The 7 Å cut assigns that region to the interior.

**The independent physical check.** Around the construction origin we can
prove that the three terminal corridors are separate outside the 4 Å cube.
Any path between their angular sectors must cross one of three vertical
half-planes. Inside the actual hull and outside the cube, expanded atomic
balls cover all 245 triangle pieces used to check those planes. Each of
the three openings lies beyond the 7 Å cube and its free path crosses the
intervening band. When the cubes are centered on the prediction, the
east–north plane contains a free probe position near $(1.476,1.476,0.032)$
Å outside the inner cube. That plane can no longer certify separation there.
Establishing a bypass would require a connected route between named arms.

In the [bent-tube control](../curved_tube_120/index.md), both bands recover
two terminal arms. Its verified ten-segment path enters and leaves each
cube once. The third opening belongs to a separate pocket. Both backends
reproduce the two experiments. The Y result qualifies connectivity and
exposes a localization error in this experimental estimator. A general
junction motif remains under study.

Open the [junction notebook](junction.ipynb) to inspect the graph distances,
atoms and geometric witnesses. To run it separately, download the
{download}`notebook <junction.ipynb>`, {download}`protocol <junction_v1/protocol.json>`,
{download}`independent certificates <junction_v1/reference.json>` and
{download}`DFND results <junction_v1/observations.json>` into the same directory.

## Which opening will a probe reach first?

Start a walker in the region containing the construction origin. Each free
face patch is equally likely, and crossing a hull patch ends the walk.
The three possible exits are fairly evenly balanced there. At three
independent points 90% of the way down the arms, each walker instead favors
its own mouth. The fractions are solutions of the finite absorbing walk.

| Starting position | East | North | West |
| --- | ---: | ---: | ---: |
| Construction origin | 30.7% | 37.2% | 32.1% |
| Eastern arm | **84.2%** | 8.5% | 7.3% |
| Northern arm | 11.7% | **73.5%** | 14.7% |
| Western arm | 15.5% | 22.9% | **61.6%** |

```{figure} junction_walk_v1/exit_fields.png
:alt: Six maps of the Y. Colors show the probability of first exiting through the east, north and west mouths, on the fine graph and on the depth groups. Crosses and rings mark the known origin and the highest exit entropy.
:width: 100%

The columns track individual mouths. The lower row groups connected regions
at the same distance from the nearest opening. Each point is a free probe
position projected onto the input plane.
```

The free position with the most balanced exits lies **1.07 Å** from the
origin on the original graph. Grouping shifts the maximum to a different
region **0.88 Å** from the origin. Both are within the declared 2.5 Å scale.
In an ideal Y with arms of unequal length the most balanced position shifts
away from the known junction. On the bent tube, a nearly even choice between
its two ends occurs near the middle. The balance describes the choice of
exit under the stated jump rule.

The three fronts launched from individual mouths give complementary evidence.
Removing their union leaves each distal point in a different arm with its own
mouth. The union itself contains 17 regions in **five disconnected pieces**.
It includes the region containing the origin and fails the requirement for a
single connected junction band. The [first-exit notebook](first_exit.ipynb)
also compares visit counts under four entry laws and explains what an
equilibrium free-energy interpretation would require.

To use it separately, download the {download}`notebook <first_exit.ipynb>`,
{download}`walk results <junction_walk_v1/first_exit_results.json>` and
{download}`protocol <junction_walk_v1/protocol.md>` together.

## Where does a probe have room at equilibrium?

Each region has three shortest distances and three first-exit probabilities,
one per mouth. It also has a volume in which the center of the 2.4 Å probe
can move. In this Y each wet tetrahedron contains one connected free region.
We integrated these volumes against all 88 expanded atomic balls. Their sum
and an integral over the entire atomic-center hull both give **78.710772 Å³**.
The latter integral uses the same geometric primitives and omits the
tetrahedral subdivision.

| Starting region | Hops east / north / west | First exit east / north / west | Accessible volume (Å³) |
| --- | --- | --- | ---: |
| Construction origin (20) | 16 / 13 / 15 | 30.7% / 37.2% / 32.1% | 1.029 |
| Most balanced exits (50) | 14 / 15 / 17 | 34.0% / 35.4% / 30.6% | 0.317 |
| Outer eastern arm (76) | 2 / 24 / 28 | 84.2% / 8.5% / 7.3% | 3.109 |

The distances end in a region incident to the specified mouth. Reaching
the ocean through that mouth adds one final crossing. The three first-exit
probabilities sum to one, so any two determine the third.

For a neutral hard probe at equilibrium in this finite hull, a layer's
statistical weight is its accessible volume. Take the layer of regions
incident to a mouth as the reference and count hops to the **nearest** mouth.
At depth eight, five regions together contain **12.789 Å³**, compared with
**0.370 Å³** at depth zero. The corresponding configurational free-energy
difference is $\ln(V_0/V_8)=-3.542$ in units of $k_BT$. Under the equal-patch
walk with entry through all hull patches, the log visit ratio for those
same layers is **−0.336**. The former measures available space. The latter
counts steps accumulated on excursions before the first exit.

```{figure} junction_profiles_v1/depth_profiles.png
:alt: Depth profiles in the three-arm tube. The equilibrium minimum at nearest-mouth depth eight differs from the jump-visit minima. Individual-mouth distance profiles use their own depth-zero references.
:width: 100%

Each point represents a depth bin one graph hop wide. A bin can pool
separate parts of different arms. All points on a curve share the same
2.4 Å probe radius.
```

The 71 connected depth groups preserve the summed equilibrium volume of
every nearest-mouth layer. Within the group containing the construction
origin, all three members are 13 hops from the north mouth. Their distances
to the east range from 16 to 17 hops and to the west from 14 to 15. The
[profile notebook](profiles.ipynb) reports these ranges and the first-exit
probabilities of the grouped walk. For example, a uniform starting position
in the accessible volume of the origin group gives a 29.71% eastern exit
probability when following the original walk. Running the grouped walk
from the same group gives 30.02%.

Region 50 has the most balanced exits
on the original graph, yet its equilibrium free energy is **1.177 $k_BT$
higher** than region 20's because its accessible volume is smaller.
Establishing a barrier to transit would also require following paths between
specified arms and testing the effect of the chosen spatial bins.

For offline exploration, download the {download}`notebook <profiles.ipynb>`
and {download}`profile data <junction_profiles_v1/profiles.json>` together.
The [frozen protocol](junction_profiles_v1/protocol.md) specifies the
supports, integration checks, coordinates and reference layers.

## What changes if one exit is farther away?

Keep the original channel graph and add three or six steps beyond every
patch of its eastern mouth. From the construction origin, each additional
step increases the distance to the east by one. The distances to the other
two mouths stay fixed. The walk can still choose a different exit.

| Extra eastern steps | Hops east / north / west | First exit east / north / west |
| ---: | --- | --- |
| 0 | 16 / 13 / 15 | 30.68% / 37.22% / 32.10% |
| 3 | 19 / 13 / 15 | 26.05% / 39.72% / 34.23% |
| 6 | 22 / 13 / 15 | 22.63% / 41.56% / 35.80% |

Where do the three routes meet? For each pair of mouths, measure the extra
hops required to visit a particular region on the way between them. Keep
the largest of those three detours. At a threshold of eight extra hops we
first find a **connected band that separates all three mouths**. It contains
the independently known origin. Removing it leaves each distal landmark
in the piece containing its own mouth. One additional region is left on
its own, with no mouth.

The band spans **31 of 85 regions**, has an internal diameter of ten hops
and contains 29.255 Å³ of the original accessible volume. This gives its
extent and leaves the precise position of the junction open. Moving the
eastern exit preserves the band by construction. The added steps cancel
from each affected pairwise detour. The [notebook](graph_arms.ipynb) also
plots the equilibrium free energy of the original detour layers. The added
states have no physical volume or time scale.

For offline use download the {download}`notebook <graph_arms.ipynb>`
and {download}`results <graph_arms_v1/results.json>`. The
[protocol](graph_arms_v1/protocol.md) specifies the intervention and how
the three-arm tree and bent passage act as controls.

## Can walks directed away from one mouth find the fork?

Choose an entry mouth. Give each region its minimum distance in interior
hops to that mouth. A walker entering through a hull patch may only move to
a neighbor at greater distance. Each eligible crossing has equal probability.
Crossing a patch of either other mouth ends the walk. A walker with no
eligible crossing is trapped under this rule.

| Entry (10,000 walkers each) | Exited east | Exited west | Exited north | Trapped | Expected successful walks per 10,000 |
| --- | ---: | ---: | ---: | ---: | ---: |
| East (α) | — | 2 | 4 | 9,994 | 4.85 |
| West (β) | 3 | — | 5 | 9,992 | 6.51 |
| North (γ) | 0 | 2 | — | 9,998 | 3.53 |

The integer columns count individual simulated trajectories. Their seeds
are 20261209, 20261210 and 20261211, respectively. The final column
comes from summing over **all** possible routes on the directed graph.
For the eastern entry, the six successful walkers followed four distinct
sequences of regions. Region 18 alone traps half of the injected probability
in the exact calculation.

On an ideal Y, the last shared node before the two destinations become
exclusive is the branching vertex for every entry. In the measured Y the
corresponding shared-side boundary nodes are 21 (east entry), 68 and 69
(west), and 55 (north). Every distal anchor gets its expected arm assignment
from every entry. The boundary sets have no common node. All three walks
can visit the construction origin, but every strictly ascending route
through it subsequently gets trapped.

In the original undirected DFN, a path entering from the east can pass
through the origin and continue to the west if it takes one level step.
Reaching the north from that origin requires at least one step back
toward the eastern mouth. Even in the ordinary bent channel, going through
the midpoint requires a level step in either direction. These are properties
of routes in graph layers. The independent geometry still supports the
passages at these probe radii.

The [protocol](outward_walk_v1/protocol.md) explains how nodes and edges
receive a share of the successful flow. Download the {download}`exact
node, edge and trap fractions <outward_walk_v1/results.json>` and the
{download}`integer samples and paths <outward_walk_v1/controls.json>`
to inspect the routes.

## Does pruning remove the traps for a walker entering through the east mouth?

Start again at the eastern mouth with the 2.4 Å probe. Allow hops to
neighbors at the **same or greater** distance from α. Repeatedly remove
regions with no such neighbor. The treatment of a region touching β or γ
matters because crossing its hull patch is a possible exit.

| Graph for 10,000 walkers entering through α | Regions retained | Exited β (west) | Exited γ (north) | Trapped |
| --- | ---: | ---: | ---: | ---: |
| Count only interior neighbors when pruning | 61 | 0 | 0 | 10,000 |
| Count a β or γ patch as an allowed exit | 74 | 2,376 | 116 | 7,508 |
| Keep the regions from which β or γ can be reached without retreating | 71 | 9,627 | 373 | 0 |

The interior-only rule deletes every patch of both destination mouths.
Keeping the exits removes 3, 4, 3 and 1 regions in four successive rounds.
Regions 78 and 79 survive because each is a legal neighbor of the other.
Both have depth four. Every route out of this pair would require a step
back to depth three. A walker that enters region 80 also has to enter the
pair. We can count a walker as trapped as soon as it enters the pair.

The measured trap count has a simple check. Every walker eventually
reaches region 76. One of its two choices enters the trap via 80. The
other reaches region 77, where one of two choices enters the trap via 78.
The trap probability is therefore $1/2 + (1/2)(1/2)=3/4$.

Traversing the allowed edges **backwards from both exits** identifies
exactly the three regions to remove from the 74. Every remaining region
has a route to a mouth. With positive probability for each allowed crossing,
walkers on this finite graph exit with probability one. All three batches
used seed 20261209. [Protocol](pruned_walk_v1/protocol.md) and
{download}`observed counts, pruning rounds and closed groups <pruned_walk_v1/results.json>`.

## Where does a walker commit to one arm?

A walker entering the Y can initially reach either of the other mouths.
At what crossing does it lose that choice? Keep the 2.4 Å probe and label
each region by the exits reachable along equal or increasing graph distance
from the entry. A **shared** region still offers both destinations. Once a
walker crosses into a region **exclusive** to one mouth, every subsequent
step keeps it on a route to that mouth. We obtained the labels by traversing
the graph backwards from each exit, then checked which crossings actual walkers used.

We treated each mouth in turn as the entry, recomputed distances on the
85-region DFN and pruned its traps before releasing 10,000 walkers. Counts in
the three exit columns are individual trajectories. Every batch reached its exits.

| Entry | Retained regions | Shared regions | Exited east (α) | Exited west (β) | Exited north (γ) |
| --- | ---: | ---: | ---: | ---: | ---: |
| East (α) | 71 | 25 | — | 9,627 | 373 |
| West (β) | 71 | 14 | 9,675 | — | 325 |
| North (γ) | 48 | 11 | 4,913 | 5,087 | — |

From the east the 25 shared regions, the 36 exclusive to the west, and the
10 exclusive to the north each form a connected set. Seven crossings lead from shared
regions into the western arm. Every northern exit uses one crossing,
55 → 54. The batch used all eight crossings. Only region **55** offers
an immediate choice of both exclusive arms. At 55, 390 walkers took 55 → 53 to
the west and 373 took 55 → 54 to the north. The other 9,237 reached the
west without visiting 55.

**Changing the entrance recovers the same region and the same three
neighbors.** From the west, 321 walkers at 55 chose 57 toward the east and
325 chose 54 toward the north. From the north, all 10,000 passed through
55, where 4,913 chose 57 toward the east and 5,087 chose 53 toward the west.
The three orientations also agree on arm membership for 47 regions. A
region assigned to the eastern arm, for example, offers both exits when
the walk starts in the east and commits to the east from either other entrance.
The resulting arms contain 24 eastern, 13 western and 10 northern regions,
each including its independently specified distal point.

Together with 55, these are the 48 regions retained from all three
entrances. Removing 55 from **that subgraph** leaves exactly the three
connected arms. The **full 85-region DFN** contains routes around 55, and
removing it there leaves all three mouths connected. Of the other 37
regions, 23 survive the eastern and western prunings and 14 survive none.
The construction origin belongs to region 20. It can lead west from an
eastern entry and east from a western entry. A northern entry prunes it.
Region 55 therefore localizes a reproducible choice of route on this Y;
its relation to the full spatial extent of the junction remains open.

The [eastern protocol](route_frontier_v1/protocol.md) and its
[three-entry extension](route_frontier_v1/other_entries.md) specify the
experiment. Download the {download}`eastern crossings and subset cuts
<route_frontier_v1/results.json>` and the {download}`three-entry region
assignments, crossings and integer counts <route_frontier_v1/three_entries.json>`
to inspect the destinations reachable from each region and the number of
walkers using each crossing.

## Do the three arms behave like corridors with one gateway?

Consider a probe in the northern arm that eventually exits through the east
or west. If every such route first passes the same region, its distance to
that gateway adds equally to the two distances. Likewise, its chance of
reaching the gateway multiplies both exit probabilities by the same factor.
We can test these two predictions on the arm regions already identified by
the directed walks, using distances and unrestricted first-exit probabilities
on the **full DFN**.

| Arm | Regions | Remote mouths $i,j$ | Range of $d_i-d_j$ (hops) | Range of $q_i/(q_i+q_j)$ | Accessible volume (Å³) |
| --- | ---: | --- | ---: | ---: | ---: |
| East | 24 | north, west | −5 to −3 | 53.94–57.60% | 30.532 |
| West | 13 | east, north | 9 to 10 | 37.38–40.40% | 10.795 |
| North | 10 | east, west | 5 to 5 | 44.28–44.32% | 10.158 |

The northern arm comes closest to the common-gateway prediction. Its
range measures the variation between the ten original regions. The directed
walk starting at the northern mouth gave 49.13% eastern exits under its
own jump rule. The volume column sums disjoint regions for a uniform
equilibrium probe. Restricting it to the northern arm gives a configurational
free-energy change of $-\ln(V_{\rm north}/V_{\rm channel})\simeq 2.05$
in units of $k_BT$ relative to the entire channel.

To check whether 55 is essential for transit, remove it from the original
85-region graph and recompute shortest mouth-to-mouth paths. East–west
still takes **30 hops**. East–north goes from **26 to 28 hops** and
west–north from **21 to 25**. Thus every original shortest route connecting
the north to either other mouth used 55, while longer routes let a probe go
around it. None of the shortest bypasses visits the construction origin
(region 20). The download preserves the union of regions on *all* equally
short bypasses for each pair. [Individual-region profiles](profiles.ipynb) ·
{download}`Arm readings and bypass supports <route_frontier_v1/arm_readouts.json>`.

On two ideal graphs with exactly four mouths, the same destination-set
calculation distinguishes one four-way crossing from two successive
three-way junctions, from every entrance. The atomic counterparts are the
[four-arm crossing](../four_arm_crossing/index.md) and the
[paired junctions](../paired_channel_junctions/index.md).

## Which routes reverse, and where do walks get trapped?

Use the same distance from the eastern mouth α throughout. A *downhill
fugitive walk* enters through β or γ and takes steps of equal or decreasing
distance until it crosses α. Every region of the full DFN at positive
distance has a neighbor one hop closer to α. At distance zero there is
a crossing to α. On this finite graph all allowed crossings have positive
probability, so eventual absorption is certain. A walker may spend time on
a level before leaving it.

| Downhill from | Walkers reaching α | Trapped | Possible regions | Walkers visiting 55 | Mean interior hops |
| --- | ---: | ---: | ---: | ---: | ---: |
| β (west) | 10,000 | 0 | 61 | 392 | 35.94 |
| γ (north) | 10,000 | 0 | 35 | 10,000 | 30.52 |

Reversing a downhill path gives a possible successful uphill path back to
its entrance. The two downhill supports share 25 regions and cover 71 of
the 85 originals. Both batches visited every possible region and directed
crossing. All northern walks entered the shared segment through 54 → 55.
Western walks entered through seven different crossings. Reversal preserves
which paths exist. Each direction has its own probabilities because each
region draws from the crossings allowed in that direction. The downhill
counts describe routes to a fixed target. [Walk protocol](fugitive_walk_v1/protocol.md)
· {download}`Counts and directed supports <fugitive_walk_v1/results.json>`
· {download}`All 20,000 ordered paths (gzip JSON Lines) <fugitive_walk_v1/paths.jsonl.gz>`.

Return to the east and release 10,000 **uphill** walkers on the complete
graph, including crossings that can lead to failure. A trap is a closed
group at one depth with neither an uphill move nor a remote exit. The 14
regions absent from the downhill union include five trap members and nine
feeders from which every possible continuation ends in a trap. Among the
71 regions on successful routes, **59 allow both escape and trapping** and
12 allow escape only. All 25 regions shared between the β and γ routes
also admit a trapped continuation.

| Fate of an eastern uphill walker | Observed out of 10,000 | Exact probability at entry |
| --- | ---: | ---: |
| Exit at β | 174 | 131/6912 |
| Exit at γ | 18 | 13/5760 |
| Trap at 15 | 1,136 | 131/1152 |
| Trap at 24 | 223 | 13/640 |
| Trap at 36 | 931 | 655/6912 |
| Trap on the level pair 78–79 | 7,518 | 3/4 |

Among successful original uphill paths the exact northern fraction is
78/733 (10.64%). The earlier walk on the pruned graph sent 373 of 10,000
north (3.73%). Locally deleting losing moves redistributes their
probabilities. Both ensembles allow the same successful paths.

The two largest flows into certain failure were 76 → 80 (5,020 walks)
and 77 → 78 (2,498). They lead to the same closed pair. At the candidate
junction 55 a walker can still exit through either mouth or reach three
different traps. At the construction origin, region 20, it can reach β or
two traps. Allowing a walker to step back toward α recovers a route to a
remote mouth from all 14 forced-failure regions. Twelve require just one
such step and two require two. The full graph and its physical exits stay
connected throughout.

The same 14 regions have no successful uphill route for **any** of the
three entrances. With γ as the entrance, 23 additional regions lose theirs.
Only region **79** belongs to a closed trap in all three orientations.
These distinctions separate terminal traps, paths feeding them, and the
parts of an arm that still offer a choice. Use the notebook to select a
region, change the entrance, inspect its escape path and count visits in
the original trajectories. [Explore the walks](fugitive_walks.ipynb)
· {download}`Download the notebook <fugitive_walks.ipynb>` · [Trap protocol](fugitive_walk_v1/trap_comparison.md)
· {download}`Per-region fates, crossing counts, exact probabilities and retreat paths for all entrances <fugitive_walk_v1/trap_results.json>`.

## How much of the Y belongs to the fork?

The first connected detour band that separates all three terminal arms on
the original graph has 31 regions, including the construction origin.
Return regions to the arms one at a time while preserving the cut and its
detour minima. Two tie orders leave **7 and 8** regions, with 6 in common.
Both retain 55 and leave the three distal anchors in the correct arms.
Both exclude region 20. Their farthest free witnesses lie 4.445 and
4.635 Å from the origin, outside the 2.5 Å witness tolerance of
the four-arm study. This Y
therefore supports a reproducible route choice and multiple valid graph
cuts. Its physical junction boundary remains undetermined.
[Extent protocol](../four_arm_crossing/protocol.md)
· {download}`Bands, cuts, witnesses and landmark comparisons <fugitive_walk_v1/extent.json>`.

## Can three transverse sections delimit the fork?

Each [graph cut](cut_extent.ipynb) separates the same three arms. The
7-region cut occupies slightly more space than the 8-region cut. They
share 7.5518 Å³ and disagree on 0.2810 Å³ of accessible volume.

We follow each arm until two successive planes each cross that arm
alone in one connected section. Use the first plane in each pair.
How much free space lies between the three planes?

| Starting cut | Cut volume (Å³) | Between planes at 1 Å steps (Å³) | At 0.5 Å steps (Å³) | Trial center error (Å) |
| ---: | ---: | ---: | ---: | ---: |
| 7 regions | 7.7141 | 30.5836 | 29.4237 | 3.789 |
| 8 regions | 7.6706 | 30.8333 | 29.8064 | 3.906 |
| 31 regions | 29.2554 | 44.6244 | 41.8600 | 3.093 |

All six reconstructions contain the construction origin and exclude
the three distal anchors. Each arm reaches exactly its own mouth.
Yet changing the step moves more volume across the boundary than
switching between the two small cuts. None of their three trial
centers meets the original 2.5 Å location criterion. The [protocol](cut_protocol.md)
keeps that test separate from the 4 Å tolerance on region witnesses.
These are candidate boundaries within the same three-mouth `Channel`.

For offline use, place the {download}`notebook <cut_extent.ipynb>`,
{download}`cut measurements <cut_extent_v1.json.gz>` and
{download}`original graph <junction_v1/observations.json>` together.

## Does the fork move when both cuts use the same planes?

The [common-plane test](common_planes.ipynb) measures from each mouth.
The 7- and 8-region cuts now give **the same central support** at all
three grid spacings. The western arm explains why. The cuts first
clear competing regions at different positions. Beyond both limits
the probe still finds two unconnected patches in each section. They
join at a westward coordinate of about 3.918124 Å.

Moving from 1 Å spacing to the bounded positions reduces the central
free volume from 29.907347 to 28.339444 Å³. The origin lies inside
both reconstructions. The original point-location tests still fail.
The [sampling protocol](common_planes_protocol.md) and the
[continuous test](section_limit_protocol.md) distinguish the
support bound, connection and extent of this particular Y.

For offline use, keep the {download}`common-plane notebook <common_planes.ipynb>`
beside the {download}`section evidence <common_planes_v1.json.gz>`.

The [three-dimensional comparison](../paired_channel_junctions/physical_parts.md)
measures the overlap between the graph bands and the checked central piece.
The [section test](../curved_tube_120/section_partition.md#from-a-route-or-a-graph-to-a-candidate-section)
checks that the three proposed frontiers isolate their own arms.

The [joint section study](../chamber_with_four_windows/joint_partition.md#other-connected-passages) uses three graph frontier witnesses in a single partition and measures the center piece. The [boundary alternatives study](boundary_alternatives.md)
compares both thinning orders and all tied frontier choices on a common arrangement.

The [terminal incidence study](../unequal_arm_junction/incidence_gate.md#change-probe-radius-on-the-y)
checks whether each three-arm candidate contains the graph witness and the independent origin.
The [corridor geometry study](corridor_core.md) locates the junction using
transverse sections and checks cuts around the resulting points.
The [junction decision](junction_decision.md) measures the common
extent at both probes and tests where this result transfers.

```{toctree}
:hidden:

system
dfnd
junction
first_exit
junction_walk_v1/protocol
profiles
junction_profiles_v1/protocol
graph_arms
graph_arms_v1/protocol
outward_walk_v1/protocol
pruned_walk_v1/protocol
route_frontier_v1/protocol
route_frontier_v1/other_entries
fugitive_walks
fugitive_walk_v1/protocol
fugitive_walk_v1/trap_comparison
cut_protocol
cut_extent
common_planes_protocol
section_limit_protocol
common_planes
boundary_alternatives
boundary_alternatives_protocol
corridor_core
corridor_core_protocol
junction_decision
junction_decision_protocol
```
