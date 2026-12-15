# How much of an obstacle does the dry graph capture?

At 0.4 Å a probe can occupy some part of **every** full-dimensional
tetrahedron in the [regular lattice](../pathological_perfect_cube/index.md).
Yet the atoms still exclude the center of that probe from 877.71 Å³
inside the hull. Where is this volume? It lies inside tetrahedra that
also contain free space.

A [dry component](../../../dfnd/dry_topography.md) groups tetrahedra
that the center cannot enter at all. We call such a group a bank.
To find the **entire excluded set**, enlarge each atomic sphere by
the probe radius and take the union inside the hull of atom centers.
In all four queries, the 61 enlarged spheres form one connected set.
They stay connected even when we require a positive overlap.

| Lattice | Probe (Å) | Banks | Fully dry tetrahedra | Dry volume (Å³) | Entire excluded volume (Å³) | Dry share of excluded volume |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Regular | 0.4 | 0 | 0 | 0 | 877.71 | 0% |
| Displaced | 0.4 | 2 | 4 | 0.0561 | 955.94 | 0.00587% |
| Regular | 1.4 | 3 | 55 | 393.02 | 1383.53 | 28.41% |
| Displaced | 1.4 | 1 | 202 | 476.30 | 1469.59 | 32.41% |

## How large is an obstacle relative to the probe?

The [displaced lattice](index.md) has two small banks at 0.4 Å.
Together they occupy about one fifth of the volume of a single
probe. Their shape tells us more. Each bank extends along a row of
atoms whose centers were exactly collinear in the regular structure.

To compare three directions, give every part of the bank equal weight
per unit volume. Find its three principal spreads. For each spread
$\sigma_i$, a uniform box would have side length $\sqrt{12}\,\sigma_i$
to give the same variance. Divide these lengths by the probe diameter.
They measure how widely the volume is distributed. The actual maximum
span and minimum thickness can differ from these lengths.

| Bank at 0.4 Å | Volume in probe volumes | Long | Middle | Short |
| --- | ---: | ---: | ---: | ---: |
| `DRY-1` | 0.01825 | 10.723 | 0.132 | 0.008 |
| `DRY-2` | 0.19109 | 7.527 | 0.156 | 0.119 |

The smaller bank has the greater longitudinal spread. In both,
the other two lengths are well below the diameter of the probe.
At 1.4 Å one dry bank contains both sets of tetrahedra. All three
equivalent lengths now exceed one probe diameter. The [broad
exit](lattice_exposure.md) survives this change.

## Which faces touch a bank?

At 0.4 Å the displaced result is `Channel` and the regular result
is `Percolating`. The classifier counts nonpermeable boundary faces
of the wet component. We traced the neighbor of each such face.

| Lattice | Probe (Å) | Dry neighbor | No neighbor across the hull | Flat neighbor | Total |
| --- | ---: | ---: | ---: | ---: | ---: |
| Regular | 0.4 | 0 | 0 | 0 | 0 |
| Displaced | 0.4 | 7 | 12 | 0 | 19 |
| Regular | 1.4 | 20 | 30 | 10 | 60 |
| Displaced | 1.4 | 66 | 4 | 0 | 70 |

A flat neighbor has zero volume. A closed face counts once whatever
its area. The curved wall where the probe touches atoms can extend
through partially accessible tetrahedra.

For the two small-probe cases the number of dry components changes
while the 49 physical openings still correspond. A bank can tell us
which tetrahedra remain inaccessible as the probe grows and where
to look for a barrier. Deciding whether a route is confined requires
following the surrounding wall along that route. These measurements
leave the public labels unchanged.

## Inspect the evidence

Read the [protocol](dry_protocol.md) and [notebook](inspect_banks.ipynb).
Download the {download}`notebook <inspect_banks.ipynb>` and the
{download}`four profiles and coverage records <dry_banks_v1.json.gz>`
to the same directory. Change the lattice and radius to inspect the
source atoms, face counts and the three lengths for any bank.

The coverage check subdivides a dry tetrahedron until one expanded
atomic ball contains the four vertices of each piece. By convexity
it covers the entire piece. All 261 dry tetrahedron occurrences
passed. A separate check of the full excluded set compares the hull
with the [previously measured free volume](lattice_exposure.md).

```{toctree}
:hidden:

dry_protocol
inspect_banks
```
