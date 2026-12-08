# Branch fronts and first-exit probabilities

Use the saved strict graphs in `junction_v1/observations.json` (SHA-256
`b2f5265f18f8fd9964820b4b8535b9f6a6d7e12ace0f5da73d4b4570d838f23b`).
The 2.4 Å Y and 1.4 Å bend, including its separate pocket, keep their
original inputs, openings and independently checked paths. The earlier hop
estimate and the exploratory counts of depth layers are already known.
Fix the following rules before inspecting the fronts or first-exit fields.

1. From each of three openings A, advance in increasing finite hop distance
   from its incident regions. At cut k retain regions at distance at least k.
   Find the last connected component containing every seed of both B and C
   just before the next cut places the two complete seed sets in distinct
   components. Keep all level-k regions of that last component. Record losing
   an opening before a split explicitly. Join the three front sets by union.
   Test whether the union is connected, avoids every opening and, when
   removed, leaves each complete opening in its own incident arm. Measure
   each distal anchor's arm only after the cut. A missing front or failed
   cut leaves a junction unresolved. Two openings supply a negative control
   for three *terminal* arms.
2. Run a discrete walk with unit conductance per connected free crossing.
   An ordinary interior patch gives a jump in either direction. A crossing
   of a hull patch absorbs at its named opening. A walker in an incident
   region may still return to the interior. Count parallel crossings with
   multiplicity. Both frozen inputs have zero coplanar seams and lack
   qualified free areas. This experiment concerns that equal-crossing law.
3. Solve all first-exit probabilities from every transient state. Verify the
   solution by independently propagating until the maximum remaining mass
   is below 1e-12. Require agreement and normalization within 1e-10. Compare
   the maximum of Shannon exit entropy (natural logarithm, retain all ties
   within 1e-10 nats) with the held-out origin, the v1 region and the three
   90%-along arm anchors. Check whether each anchor favors its own mouth.
   Report the distance of every maximizing region's saved free witness from
   the origin against the existing 2.5 Å scale. A witness only samples its
   region's support.
4. Repeat on the connected equal-nearest-ocean-depth groups. Sum internal
   and exit conductances and retain internal jumps as self-transitions.
   Compare each lifted macro probability with its original region value
   and with the degree-weighted conditional mean in each group. Check
   strong lumpability using individual one-step probabilities to every
   group and mouth, with tolerance 1e-12. Keep all group memberships.
5. Compute expected interior visit fractions for injection from each mouth
   and from all hull patches equally. Include the starting visit and stop
   on first exit. For matched injection, verify occupation proportional
   to total incident conductance. These jump counts depend on the entry
   and transition laws. Equilibrium free-energy barriers would require
   an independently justified equilibrium measure and reaction coordinate.

Analytic controls use trees with three arms of lengths (4,4,4) and (2,6,8)
including the final absorbing edge. With unit conductances, the junction's
first-exit probabilities are proportional to each inverse arm length. All
three directed fronts should recover the junction. A symmetric diamond
tests exact grouping and a divided cross-section tests loss of kinetic
information. Geometric interpretation follows inference. The physical
certificates establish connectivity and arm identity. The random walk
is a model on this graph.
