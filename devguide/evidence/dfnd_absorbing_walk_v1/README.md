# How aperture weights change escape through two mouths

An exploratory calculation on the frozen `two_openings_pinhole` shell compares
two random walks on the same strict DFN. A 1.0 Å probe can reach both openings
from the origin. The walk picks an incident free face patch with probability
proportional to its weight. Crossing an interior patch moves to its other
region. Crossing a hull patch ends the trajectory at its named mouth. The
last crossing counts as a step. [BenchLab geometry and independent topology](../../../docs/content/benchlab/synthetic/two_openings_pinhole/index.md)

| Rule for choosing a patch | Exit through large mouth | Exit through small mouth | Mean steps to either exit |
| --- | ---: | ---: | ---: |
| Unit weight per connected patch | 69.26% | 30.74% | 114.47 |
| Weight proportional to free patch area | 96.65% | 3.35% | 246.54 |

These are results for the two discrete models with a fixed starting point.
The independent BenchLab reference establishes connectivity. Physical splitting
probabilities and times in seconds would require a separate diffusion model
and independent transport controls.

## Geometry and weights

TopoMT revision `41b38c9f78ff5c7e1f528a5c207c5c2378457670` produced the
graph through the [BenchLab query](../../../devtools/benchlab/catalog_topology.py).
The [catalog PDB](../../../topomt/data/synthetic/two_openings_pinhole.pdb)
has SHA-256 `38cd69e0070865cb4522939153ce07a2cec73f3db79f62b3e48fd157acb9c96b`.
Its 93 argon atoms have radius 0.188 nm. The probe radius is 0.1 nm. The
origin belongs strictly inside source tetrahedron 195 with zero-based atom
indices 4, 24, 46 and 73. Its connected free region is node 54.

There are 82 local wet regions and 125 free patches on 103 distinct triangular
faces, without coplanar seams. Nineteen faces have more than one free patch.
The large opening at positive $y$ consists of six patches totaling 53.029 Å².
The small opening at negative $y$ consists of two totaling 0.8782 Å².
This accounts for 1.63% of the total free exit area. Computing the exit
probabilities from the origin also requires traversing the internal patches.
These are estimates of the area available to the probe center. The public
`Mouth.area` uses the full carrier triangles. [Area definitions](../../../docs/content/dfnd/measurements.md#areas-radii-and-depth)

For each face, intersect all probe-expanded atomic balls with its plane and
decompose the uncovered triangle with [`decompose_face`](../../../topomt/dfnd/core/physical_arrangement.py).
The pilot used a numerical margin of $10^{-10}$ nm and up to 5,000 work units
per call. It tried vertex permutations until the strip inventory resolved and
the region count matched the strict graph. Each positive-width strip witness
was projected back into the triangle using barycentric coordinates, checked
against all expanded balls and located by the [strict region locator](../../../topomt/dfnd/core/probe_regions.py).
All strips in each connected piece mapped to the same native patch. Integrating
the line and circle-arc boundaries by antiderivatives and by numerical
quadrature on the same strips agreed within $1.7\times10^{-16}$ nm² per patch.
That difference checks the integration arithmetic. Both evaluations use the
same numerical geometric partition.

## Replay the walks

[Patch weights and destinations](pinhole_patches.tsv) contains the 125 patches
in native ID order. Areas are in nm². Each internal row supplies a transition
in both directions. Each boundary row supplies one exit. From this directory,
the following calculation reproduces both mouth probabilities and the expected
step count from the origin. [Absorbing Markov chains, chapter 11.2](https://math.dartmouth.edu/~prob/prob/prob.pdf#page=427)

```python
import csv

import numpy as np

with open('pinhole_patches.tsv', encoding='utf-8') as stream:
    patches = list(csv.DictReader(stream, delimiter='\t'))

n = 82
mouths = {'large': n, 'small': n + 1}
for rule in ('equal', 'area'):
    weights = np.zeros((n, n + 2))
    for patch in patches:
        start = int(patch['region_i'])
        end = int(patch['region_j']) if patch['region_j'] else mouths[patch['absorbing_mouth']]
        weight = 1.0 if rule == 'equal' else float(patch['free_area_nm2'])
        weights[start, end] += weight
        if end < n:
            weights[end, start] += weight
    transition = weights / weights.sum(axis=1, keepdims=True)
    rhs = np.column_stack((transition[:, n:], np.ones(n)))
    results = np.linalg.solve(np.eye(n) - transition[:, :n], rhs)
    print(rule, results[54])  # large exit, small exit, steps
```

Two independent samples of 20,000 walkers started at node 54. Under equal
weights, 6,156 exited through the small mouth and the mean was 114.78 steps.
Under area weights, 653 used it and the mean was 245.30 steps. Both observed
fractions and both means lie within one Monte Carlo standard error of their
respective linear solutions. The generator was NumPy PCG64 with seed sequences
`[20261206, 0]` and `[20261206, 1]`, choosing from destinations in ascending
ID order for the live walkers at each step.

## Two controls for interpreting the result

- Starting just inside an entrance asks a different question. Select an entry
  patch uniformly within each mouth under both models. From the large mouth
  the chance of crossing the shell and leaving through the small one is 5.19%
  with equal weights and 0.89% with area weights. In the opposite direction it
  is 15.56% and 43.42%, respectively. The starting distribution belongs in
  every mouth-to-mouth comparison.
- In the [ideal regular tetrahedron fixture](../../../docs/content/benchlab/synthetic/regular_tetrahedron/artifacts/regular_tetrahedron_v1/input.json),
  the edge is 5.3 Å and the four atomic radii are 1.7 Å. For probes of 1.20
  and 1.35 Å the free area per face is approximately 0.141396 and 0.00051679 Å².
  Subtract the three occupied circular sectors from the equilateral face and
  add back their pairwise overlaps inside it. The fourth ball misses the face
  plane and the three disks have no common interior at these radii. The free
  areas differ by a factor of about 274. Symmetry gives each exit probability
  1/4 in both walks from the single region. A physical escape time also needs a
  residence-time model. [A Brownian narrow-escape control](https://arxiv.org/abs/math-ph/0412048)

For communication between chambers, a related observable is the probability
of reaching the second core before returning to the first or escaping. The
crossings on successful trajectories can locate a candidate throat. Cutting
its full section tests whether alternative routes remain. A sealed dumbbell
still admits these interior questions, with escape absent as a possible
outcome. [Interior-path controls](../../../docs/content/benchlab/synthetic/dumbbell/index.md) · [Transition path theory for Markov jump processes](https://doi.org/10.1137/070699500)

## Excursions from the ocean

Start the clock just inside a chosen mouth and stop on the first crossing back
to the ocean, including the exit step. In this experiment both the entry patch
within that mouth and every subsequent jump are weighted by free patch area.
The earlier entrance control chose the entry patch uniformly. The graph and
the 1.0 Å probe are the same.

| Entry mouth | Reach the origin region at least once | Exit at the opposite mouth | Median steps to either exit | Mean steps to either exit | Mean steps given an opposite-mouth exit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Large | 20.81% | 0.7071% | 3 | 57.56 | 266.41 |
| Small | 43.55% | 42.6964% | 4 | 119.06 | 266.41 |

The difference in crossing probability coexists with equal conditional transit
times. Reversing a successful path exchanges the two mouths. Each interior
patch has the same weight in either direction, and the entry law uses those
same weights at the boundary. The ratio of the two path probabilities depends
only on the total weights of the two mouths, so the *whole distribution* of
duration agrees after conditioning on a crossing. With entry proportional to
area across both mouths, 1.629% of excursions start at the small mouth and the
same fraction end there. Each crossing direction then accounts for 0.696% of
all excursions. A reservoir can generate reversible excursions even when
each recorded trajectory stops on return.

To reproduce the table, run this block after the replay above, whose final
iteration uses area weights. If $Q$ is the matrix of interior jumps and $H$
holds the two exit probabilities, $(I-Q)^{-1}H$ gives the mean of the step
count times each exit indicator. The ratio of expected visits to node 54
from a source and from node 54 itself gives the probability of reaching it.

```python
inside = transition[:, :n]
system = np.eye(n) - inside
exits = results[:, :2]
time_by_exit = np.linalg.solve(system, exits)
visits_to_origin = np.linalg.solve(system, np.eye(n)[:, 54])
for entrance, opposite in ((0, 1), (1, 0)):
    entry_weights = weights[:, n + entrance]
    source = entry_weights / entry_weights.sum()
    crossing = source @ exits[:, opposite]
    surviving = source.copy()
    median = 0
    while surviving.sum() > 0.5:
        surviving = surviving @ inside
        median += 1
    print(source @ visits_to_origin / visits_to_origin[54], crossing, median,
          source @ results[:, 2], (source @ time_by_exit[:, opposite]) / crossing)
```

### Which node occupancy has a thermodynamic interpretation?

For a common reservoir with matched entry and exit weights, let $b_i$ be the
sum of exit weights at node $i$ and $d_i$ the sum of all its incident weights.
Inject with probability $b_i/\sum_j b_j$. The mean visit count per excursion
is then $d_i/\sum_j b_j$, as can be checked by substituting it in the balance
of incoming and outgoing visits. In this ensemble 21.18% of excursions reach
node 54, and 9.57% of all interior visits are spent there. The first number
counts each excursion once. The second counts every return. A profile
$-\ln(p_i/p_j)$ made from visit fractions depends on the jump rule and source.

A neutral hard probe in canonical equilibrium on a specified finite domain
has uniform density over allowed center positions. Regions of free volumes
$V_i,V_j$ thus have $F_i-F_j=-k_BT\ln(V_i/V_j)$. A chamber made of disjoint
wet regions has volume $V_A=\sum_{i\in A} V_i$. Subdividing one node preserves
the chamber's configurational weight and changes the individual node weights.
A continuous-time model with symmetric conductances $g_{ij}$ and jump rates
$k_{ij}=g_{ij}/V_i$ has
this interior time occupancy under matched reservoir exchange. Its mean
holding time at $i$ is $V_i/\sum_j g_{ij}$, including exits. To assign
seconds, the conductances need units of volume per time and independent
transport evidence, for example a narrow-escape diffusion solution. Test also
whether the waiting time and the preferred next exit depend on which patch
the probe entered through. Such memory matters when a region is represented
by one Markov state. Multiplying every conductance by the same factor preserves
occupancies and splitting probabilities while scaling every time inversely.
[Narrow escape](https://arxiv.org/abs/math-ph/0412048)

A separate equilibrium experiment can vary the probe radius. Choose positions
uniformly in the free space at $r_1$ in a fixed hull. After an instantaneous
increase to $r_2$, the fraction still allowed is $V(r_2)/V(r_1)$, which gives
the configurational free-energy difference. This is the hard-exclusion limit
of a sudden work protocol. The fixed-radius walks above measure passages.
The [thermodynamics and kinetics plan](../../DFND/probe_thermodynamics_and_kinetics.md)
works out this volume ratio for the shell with an opening and develops a
maximum-caliber experiment for inferring path probabilities from measured
constraints. [Jarzynski's work identity](https://doi.org/10.1103/PhysRevLett.78.2690) · [Maximum caliber](https://doi.org/10.1103/RevModPhys.85.1115)

### Exit from a node, exit from a basin and flight between basins

For a microstate $i$ in the continuous-time model, the total exit rate is
$\sum_{j\ne i} k_{ij}$. For a basin $A$ made of several nodes, specify where walkers
start and record the survival curve $S_A(t)=\Pr(T_{A^c}>t)$. Its exit rate
among survivors is $-d\ln S_A(t)/dt$. Recording the first exit destination
also splits this rate by neighboring basin or mouth. An exponential survival
curve justifies a single constant total rate for that starting distribution.
In the area-weighted walk from the large mouth, 48.50% escape on the first
step. A geometric lifetime with the measured mean of 57.56 steps predicts 1.74%.

Define a flight from core $A$ to core $B$ from the last departure from $A$
until the first arrival at $B$ on a successful excursion. Record the probability
of success as well as its duration when a return to $A$ or escape to the ocean
can terminate an attempt. An analytic control has two single-node chambers of
equal volume $V$ joined only through a neck node of volume $v$, with the same
conductance $g$ on each link and reflecting outer walls. The walker starts in
the first chamber.

| Observable in the three-state control | Mean |
| --- | ---: |
| Time to leave the chamber node | $V/g$ |
| Time to first reach the other chamber, including returns | $(2V+v)/g$ |
| Flight time from departure to arrival, given a successful attempt | $v/(2g)$ |

Each neck visit lasts $v/(2g)$ on average and has probability $1/2$ of success.
The waiting before the last departure can therefore dominate the full first
passage. Both chambers have the same equilibrium free energy for every $g$.
For a geometric control, the two chamber anchors in the BenchLab dumbbell
communicate internally at 1.4 Å and separate at 2.2 Å. At the larger radius
the internal crossing probability is zero and a conditional flight time is
undefined. The certificate establishes reachability at these radii. [Dumbbell
reference](../../../docs/content/benchlab/synthetic/dumbbell/index.md) · [Transition paths and reactive flux](https://doi.org/10.1137/070699500)

Keep the finite wet components when sharing an ocean. A single excursion
visits one component. If the ocean sends a fraction $a_c$ of entries to
component $c$ and an excursion there lasts a mean $t_c$, its share of total
interior time is $a_ct_c/\sum_d a_dt_d$. An enclosed void contributes to an
internally seeded experiment. External waiting times and the return law
between mouths are additional inputs for rates between components through
solvent. In the six-atom control, two open components at 1.4 Å communicate
only by leaving the hull. [Separated gates](../../../docs/content/benchlab/synthetic/separated_gates/index.md)
