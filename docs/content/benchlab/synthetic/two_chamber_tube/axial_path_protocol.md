# Check a line between two openings

## Predictions before measuring

Use the [two meshes of the same four-ring tube](buried_split.md) and
the three probe radii frozen for each of the two selected controls in
[the volume study](throat_volumes.md). Retain the other two abstentions.
The supplied end centers are at $x=\pm0.75$ nm and $y=z=0$. The
declared support is the finite hull. No path can visit the exterior.

1. Test the straight segment between these points. Expect strict
   passage at the starting and lower probes. At the upper probe both
   ends still fit but the interior separates. A certificate for the
   entire free space must confirm the separation.
2. The length is 1.5 nm and the length divided by the chord is one.
   The four atoms of the second ring (IDs 4–7) should tie at
   $x=-0.25$ nm, 0.5 nm from the left end. The limiting probe radius
   is $\sqrt{9/32}-5/16$ nm. Every route crosses this plane. The
   nearest of the four corners is farthest at its center, so the
   straight route attains the supremum in this control. Tangency
   excludes equality. The buried balls cannot change this bound.
3. Reconstruct the passage through the strict Python DFN. At the
   supplied throat expect incident face patches on the original mesh
   and one interior node on the modified mesh when open. Retain all
   simultaneous incidences at a mesh edge. Never impose an arbitrary
   order on them.
4. Then hide the coordinates of the supplied endpoints, throat and
   axis. In a component with exactly two openings try a chord between
   the means of the distinct source centers incident on each opening.
   Require both endpoints to lie on their intended openings and check
   the whole chord and its passage sequence. This should reproduce
   the axis on these square rings. Abstain on a failed check.
5. Transfer to the [bent tube](../curved_tube_120/index.md). At 1.4 Å
   expect the supplied ten segments to pass and the chord to fail.
   At 3.0 Å expect both supplied candidates to fail. Compare the
   opening-based proposal with these observations separately. Its
   failure would say nothing about other routes.

## Checks and scope

Use exact source values in nm. For each segment project every center
onto the closed segment. Require positive clearance, check the complete
segment with the independent reference and preserve all tied minimizers.
Enclose length, arc position, clearance and tortuosity to an absolute
width at most $10^{-12}$ in nm or dimensionless units as appropriate.
Reject repeated adjacent positions, a zero chord, out-of-domain points,
a false passage order or an unproved transition. Compare the whole
ordered sequence after reversing the path. Keep failed candidate
measurements distinct from accepted paths.

This experiment measures a specific path. It gives an upper bound on
the shortest feasible length and a lower bound on the supremal
capacity when accepted. It cannot select a unique centerline in a
general passage. Preserve distinct exits and circuits. Curved inference,
transverse profiles, wall areas and route comparisons require additional
controls.
