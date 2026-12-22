---
summary: Qualify equal-patch and free-area walks on the strict DFN, including coplanar overlaps, parallel passages and sealed regions.
issue: https://git.uibcdf.org/MolI/topomt/issues/183
status: resolved
opened: 2026-12-06
closed: 2026-12-22
severity: medium
verification: measured
area: [dfnd, benchlab, validation]
guard: tests/test_pinhole_kinetics.py::test_frozen_pinhole_reproduces_origin_and_both_entries_with_checked_tail
normative:
blocked_by: []
supersedes: []
---

# Measure probe escape and transit in graph steps from free face patches

## What

Construct absorbing walks on the strict wet regions using an explicit entry
law, competing exits and a declared rule for each physical passage. Measure
hitting probabilities, visits, waiting and successful transit in jumps.

## How

Keep ordinary shared-face patches, common free pieces across opposite
triangulations and hull exits distinguishable. Enumerate each crossing once,
retain parallel passages and solve the transient system after classifying
destinations and closed classes.
[Development plan](../DFND/probe_thermodynamics_and_kinetics.md#kinetics-from-a-node-to-a-basin)

## Why

The frozen pinhole case has 82 wet regions, 125 patches and no coplanar seams
at 1.0 Å. From its origin, the small-exit probability changes from about
30.74% to 3.35% when free area replaces equal patch weights.
[Frozen walk and replay](../evidence/dfnd_absorbing_walk_v1/README.md)

## What was refuted

A single unweighted entry per neighboring region discards parallel passages.
The existing pinhole pilot cannot test overlap accounting because it has no
seams.

## Scope and exclusions

This study reports steps and event probabilities. Assigning physical time
requires a separately validated transport model.

## Acceptance criteria

- Reproduce the interior and two mouth-entry pinhole results. Check analytical
  symmetry, coplanar opposite diagonals, parallel passages and the free area
  of a known aperture.
- Check linear solutions against independent propagation or sampling with
  stated error. Include sealed, unreachable and successful transit outcomes,
  with an undefined conditional time for zero success.

## First-exit fields on the Y and bend

The [Y study notebook](../../docs/content/benchlab/synthetic/branched_tube_y/first_exit.ipynb)
compares the first absorbing hull patch from every region of the frozen Y,
the bent channel and its separate pocket. Each connected patch contributes
one unit of conductance. An interior region incident to a hull patch can
still return to the channel. For the Y at 2.4 Å, the distal east, north
and west anchors reach their own mouths with probabilities 84.20%, 73.52%
and 61.64%. At the bent channel's reference midpoint its two probabilities
are 49.69% and 50.31%. The detached pocket escapes to its one opening.

Grouping connected regions of equal distance from the nearest mouth reduces
the Y from 85 states to 71. Aggregate each conductance, including both
directions of a transition within a group as self-transitions. Thirteen
groups have members with different one-step probabilities to the other
groups or exits. Assigning a single macro probability to each member
changes an exit fraction by up to 3.28 percentage points. Comparing to a
degree-weighted *mean* within each group still gives a maximum difference
of 2.63 points. The direct solution agrees with accumulated absorption by
successive propagation to better than 1e-10 in each of the six walks.
The remaining probability mass is below 1e-12 for every starting state.

Injection uniform over all hull patches makes visit fractions proportional
to incident conductance. Injecting only at one mouth changes those
fractions. For example, the eastern distal region receives 3.51% of visits
from eastern injection and 0.32% from northern injection. Counts of jumps
cannot supply equilibrium region volumes or a physical free-energy barrier.
The analytic three-arm controls explain the effect of unequal arm lengths.
The [geometric report](../pending_proposals/dfnd_channel_junctions.md#individual-opening-fronts-and-competing-exits-2026-12-07)
gives the spatial tests. Coplanar seams, measured free-area weighting for
these graphs, sealed classes and physical timing retain their own criteria.

Replay using the frozen source and save the new JSON to a chosen path.

```bash
python -m devtools.benchlab.junction_walk_study first_exit_results.json
```

The [Y depth profiles](dfnd_probe_configurational_weights.md#configurational-weights-on-the-three-arm-tube)
now compare original and grouped jump visits with the independently checked
accessible volumes. With matched injection the log visit ratio at nearest
depth eight relative to zero is −0.336. The equilibrium configurational
profile over the same bins gives −3.542 in units of $k_BT$. This case
separates the two ensembles quantitatively. A graph-step clock and a
positional equilibrium measure describe different observables.

## Per-mouth descriptors on a public channel

For a strict DFND channel with all its mouths registered,
`Topography.get_channel_mouth_profile(feature_id)` now supplies interior
hops and first-exit probabilities for every region on demand. The result
keeps the query key, physical probe radius, source tetrahedra, witnesses,
public mouth IDs and the equal-crossing convention. The sparse solver
reproduces the saved 85-region Y and 120-region bent channel. An explicit
three-passage test counts a coplanar overlap once. Two hull mouths incident
to the same region retain their distinct patch counts and probabilities.
[Public example](../../docs/content/user/reading_topography.md#which-exit-can-a-walker-reach-from-here)

On the bent channel, six extra graph steps at the entry mouth lower
the midpoint's entry-exit probability from 49.69% to 45.45%. On the
Y, removing the series chains analytically gives the explicit walk's
probabilities to within $2.4\times10^{-14}$ across both cases and all
three interventions. These descriptors apply independently of how a
junction is classified. Area-weighted passage, a physical time scale
and the other earlier #183 acceptance criteria remain open.
[Experiment on both tunnels](../../docs/content/benchlab/synthetic/branched_tube_y/graph_arms.ipynb)

In a separate directed walk, inject through one mouth and admit only steps
of increasing distance from that mouth. The DAG permits exact forward and
backward probability propagation with rational weights. For eastern entry
on the Y the probabilities of a western and northern exit are respectively
13/98304 and 13/36864. Among successful walks this is 3/11 and 8/11.
Of 10,000 sampled trajectories with seed 20261209, two exited west, four
exited north and 9,994 got trapped. The unrestricted public first-exit
profile and this experimental directed walk describe different ensembles.
[Rule, exact fractions and sampled routes](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#can-walks-directed-away-from-one-mouth-find-the-fork)

## Nondecreasing walks after pruning the eastern-entry graph

On the same 85-region Y, preserve the two remote absorbing mouths and
iteratively delete regions with no equal- or higher-depth successor.
Four rounds leave 74 regions. Regions 78 and 79 form a closed level-four
pair. Region 80 feeds it. Exactly three quarters of uniformly injected
walks enter this trap. The seeded sample gives 7,508 trapped, 2,376 western
exits and 116 northern exits. A literal interior-neighbor peel instead
leaves 61 regions and removes every remote hull patch.

Reverse reachability from the remote hull patches removes 78, 79 and 80
from the 74 survivors. The earlier minimum-retreat calculation on the
original graph independently recovers those 71 viable regions. Keeping
their induced graph changes the available choices at each affected region.
All 10,000 walkers in this second batch exit, 9,627 west and 373 north.
This experiment supports the reachability interpretation of nondecreasing
routes and the distinction between a missing move and an absorbing level.
[Protocol and full evidence](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#does-pruning-remove-the-traps-for-a-walker-entering-through-the-east-mouth)

To reproduce the three batches from the checkout, choose an output path.

```bash
python -m devtools.benchlab.pruned_outward_walk pruned-walk-results.json
```

## Shared and exclusive routes from three entrances

Recompute each region's minimum hop distance for the selected entry and
keep the routes with zero retreat to another mouth. The runs on the Y use
one vote per surviving crossing and 10,000 walkers per entry. From east,
9,627 exit west and 373 north. From west, 9,675 exit east and 325 north.
From north, 4,913 exit east and 5,087 west. Every walker exits. Every
region/destination pairing predicted by reachability and every crossing
from a shared to an exclusive region was sampled in the corresponding run.
The independent minimum-retreat calculation agrees on each reachable
destination, including the regions a finite sample might have missed.

At region 55 the two next hops lead directly into separate exclusive arms.
763 eastern entrants, 646 western entrants and all 10,000 northern entrants
visit it. The per-entry exit totals also count walkers that chose an arm
elsewhere. These measurements describe the directed equal-patch experiment.
The [junction report](../pending_proposals/dfnd_channel_junctions.md#the-choice-of-arm-from-each-entrance)
tests which of its boundaries separate the original DFN.
[Node and crossing counts](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#where-does-a-walker-commit-to-one-arm)

```bash
python -m devtools.benchlab.pruned_route_frontier east-frontier.json
python -m devtools.benchlab.three_entry_frontiers three-entries.json
```

## Fugitive walks and the cost of escaping a trap

Fix the eastern distance on the 85-region Y at 2.4 Å. Going downhill
from west or north to the absorbing east on the complete graph reproduces
the reverse of every successful uphill route, including level steps.
All 10,000 entrants from each source reached the east. The northern paths
all used 54 → 55. The western paths joined the shared segment through
seven crossings and 392 used 53 → 55. The two supports have 61 and 35
regions, with 25 in common. Allowed paths are reversible in this sense.
Their probabilities depend on the crossing choices at each step.

Compare these supports with the original unpruned uphill experiment.
A closed equal-depth group has neither a higher successor nor an exit.
For each remaining level group solve the absorbing equations with rational
probabilities and one vote per patch. Independent reverse reachability,
the one-step equations and the minimum retreat cost cross-check each
classification. From the east the four closed groups are {15}, {24},
{36} and {78,79}. Nine other regions lead inevitably into them, 59 permit
either trapping or escape, and 12 permit only escape. The eastern batch
gave 174 west, 18 north and 9,808 trapped. The exact entry probability
of trapping is 33827/34560. Among successful paths the exact northern
fraction is 78/733. Pruning changes transition probabilities and gives a
different exit split on the same viable support.

From the east, 12 of the 14 forced-failure regions need only one decreasing
step to escape and two need two. The full data include shortest-retreat
witness paths and the first crossings at which a walker loses every
remote exit. Repeating the experiment from the west and north gives 14
and 37 forced-failure regions. Fourteen are common to all orientations,
and 79 is the only region belonging to a terminal trap in all three.
These are directional constraints on a physically connected channel.
Equilibrium volumes, unrestricted first-exit probabilities, physical
crossing rates and any calibrated time retain their own definitions.
[All batches and exact per-region probabilities](../../docs/content/benchlab/synthetic/branched_tube_y/index.md#which-routes-reverse-and-where-do-walks-get-trapped)

```bash
python -m devtools.benchlab.fugitive_walk downhill.json --paths paths.jsonl.gz
python -m devtools.benchlab.fugitive_traps unpruned-uphill.json
```

## Free crossings on the staggered chamber

The [five-mesh study](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/branch_measures.md)
uses the original open graph at 0.9375 Å, including 80 connected seam
overlaps and 40 hull exits across the five meshes. Each free piece is
identified by its exact witness. Within each planar power cell, integrate
the area outside the projected disk of radius $R$ by the flux of
$x(1-R^2/|x|^2)/2$ for $|x|>R$, with $x$ relative to the disk center.
Extend the field by zero inside. It vanishes on the circle. Exact
predicates select the exterior edge segments. Outward square roots
and arctangents bound their contributions. When the disk separates
corners, assign each radial wedge to its free corner. Require positive
passage bounds, accounting for coincident power cells only once.
Sum common pieces back to **both** incident free patches before
replacing their one-sided records by the shared crossings.

The [analytic tests](../../tests/test_crossing_area.py) include a disk
that produces four free components and opposite square diagonals.
The [graph tests](../../tests/test_branch_areas.py) preserve parallel
crossings and compare plane sums with independent square tilings.
We first reproduce the archived equal-crossing probabilities. For
area weights we eliminate transient nodes with positive conductances,
bound all three first hits by interval arithmetic and check the
midpoint weights by exact elimination and sparse solution. The
largest reported center-first interval for either start law is
narrower than $6 \times 10^{-11}$. Ocean escape has zero probability
before a target from every registered start.

See the [decision and replay](../pending_proposals/dfnd_channel_junctions.md#free-volumes-and-crossing-areas-on-the-same-five-meshes).
This control tests competing targets. Entry through each external
mouth, held-out path statistics, waiting and successful transit
still have separate acceptance criteria.

## First crossing and eventual target

The [paired walks](../../docs/content/benchlab/synthetic/chamber_with_staggered_arm_closures/fixed_sections.md)
retain the first plane and the eventual target on the same path.
For a start $v$ inside the band, let $L_v(u)$ be the chance of first
leaving it into exterior node $u$ of the finite graph. The chance of
leaving through plane $s$ and later ending at $t$ is
$\sum_{u\in s} L_v(u) H_u(t)$, where $H$ is the original competing
first-hit field with absorbing values on the targets. Conformity,
connectivity and absence of bypasses make the side unambiguous.
A start at a landing node already on a target has zero further steps.
Retain all six combinations, including the ocean, and compare both
marginals with separate direct solves. Only opposite final outcomes
measure a side change here. The number of recrossings is unknown.

The [propagation check](../../tests/test_fixed_section_controls.py)
marks the crossing plane from triangle coordinates and propagates mass
over individual passages while remembering the first plane. It rounds
each transition and mass transfer down on a grid of $10^{-21}$.
The difference between one and total absorbed mass bounds the omitted
contribution to each event, including the transient tail. It falls below
$10^{-8}$ for all 85 band nodes under both kernels. All 1,020 joint
intervals overlap those from harmonic elimination. This numerical
check shares the graph and the area inventory with the solver.
[Geometric interpretation and reproduction](../pending_proposals/dfnd_channel_junctions.md#first-crossing-and-later-return-on-the-same-branch)

These 170 calculations check paired probabilities in graph steps. The
pinhole, conditional time and disconnected controls received a separate
replay below.

## Resolution, 22 December 2026

The [frozen pinhole replay](../evidence/dfnd_absorbing_walk_v1/pinhole_kinetics_v1.json)
reproduces the origin and both mouth-entry experiments under equal and
free-area weights. It also replays uniform entry with area-weighted
steps. From the origin the small-exit fraction is 30.74% by count and
3.35% by area. With matched area entry, opposite-mouth crossing
probabilities are 0.7071% from the large mouth and 42.6964% from the small
mouth. Both directions give 266.41 steps conditional on successful
transit. The medians to either exit are 3 and 4 steps. The final hull
crossing counts as one step.

Forward mass propagation checks the linear system for absorption, visits,
the first hit of the origin and the exit-weighted moment. At termination
less than `1e-13` of each source remains inside. A 64-step survival bound
gives an omitted first moment below `7.7e-10` steps. The observed moment
discrepancy is below `7.2e-10` steps. The tail estimate and observed errors
use binary64 inputs and arithmetic. The [planar geometry checks](../../tests/test_crossing_area.py)
and [seam and parallel-crossing checks](../../tests/test_branch_areas.py)
exercise earlier area inputs, including opposite diagonals and separated
free portions of a face.

The analytic three-state control separates a mean dwell of 3 arbitrary
units, a first arrival after 8 units with possible returns and a
successful final flight of 1 unit. Assign conditional time only on
positive success probability. The [dumbbell anchor guard](../../tests/test_dfnd_anchor.py)
checks that the two sealed rooms communicate at 1.4 Å and separate at
2.2 Å while both anchors still fit. From one room a finite-graph walk
then has zero probability of hitting the other. A physical clock remains
under [#185](https://git.uibcdf.org/MolI/topomt/issues/185).

```bash
python -m devtools.benchlab.pinhole_kinetics pinhole_kinetics.json
```

The focused walk and geometry selection passed 32 tests in 28.78 s, at
329,028 KiB peak RSS. The final pinhole replay and the additional wall,
source-ownership and reporting controls passed in a further 19-test
selection. The [final receipt](../evidence/dfnd_absorbing_walk_v1/pinhole_kinetics_v1.json)
has SHA-256 `b8ae06aad526d4d897379e25fcd0c535f41123cd19dd3fc8b9b4f9209a9bdbe5`.
