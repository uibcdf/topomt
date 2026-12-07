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
