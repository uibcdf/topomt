# Measuring both sides of the four-ring throat

Use the existing [paired meshes](buried_split.md) and their frozen
search. The only new input to the measurement is a supplied plane
at $x=-0.25$ nm. Keep the selection of probe radii independent of it.

## Predictions before integration

Use `narrow_interval` first, then `throat_first`. For each use the
starting probe of 0.215 nm and the lower and upper endpoints from
`prediction.bounds` in `buried_split_results_v1.json.gz`. Match the
original 16-site search at the same binary64 radii. Repeat on the
20-site mesh after checking that each added ball stays inside its
host. Keep the earlier abstentions for `reverse` and `simultaneous`.

At each probe the two meshes should give the same left, right and
whole free volumes. At the first two probes the plane follows
tetrahedral faces in one mesh and divides a single connected wet
region in the other. At the upper endpoint it separates that
parent's two descendants, each leading to its own original exit.

For a wet region $i$, let $L_i$ and $R_i$ be its allowed volumes on
each side. The least symmetric difference from the physical left
side achievable by selecting whole nodes is

$$
E = \sum_i \min(L_i,R_i).
$$

Expect zero on the original mesh. On the modified mesh expect a
positive error at both connected probes and zero at separation.
Compute both choices for a crossing node. Check connectedness and
which mouths the selections contain before interpreting this bound
as attainable by a corridor cut. Record an error above the minimum
separately. A witness can identify a region but cannot put all its
volume on one side.

## Independent geometry and checks

- Verify axial clearance and full-plane coverage against the ring
  of four equal balls. At all three radii any free point on the
  plane must satisfy $|y|,|z|<1/64$ nm. Outside that square the
  squared distance to a nearest corner is at most
  $(23^2+24^2)/64^2$ nm². In the modified mesh that square lies
  strictly inside the section of the tetrahedron of atoms 16–19.
  Use this exclusion and component ownership to prove empty sides.
- Check the full hull and both closed subdomains against all atoms
  with the reference validator. Match the axial points, both real
  mouths and the throat. The shared section has zero volume. Its
  free patch in each half is an artificial boundary while open.
  Only the original end patches are exits.
- Rebuild the strict Python DFN. Match node and patch ownership and
  integrate each local region in the three domains. Require conservation
  per node and for the whole at fixed radius. For each physical volume
  require a common intersection of the two meshes' sums, direct integrals
  and independent reference intervals, with outward widths at most
  $10^{-9}$ nm³. Resolve positive contributions by positive lower
  bounds. Preserve any unresolved measurement.
- Check direct transfer to the starting parent and transfer via
  the lower probe. Quantify the volume lost as the probe grows.
  Do not require conservation across radii. Compare left and right
  equilibrium weights under uniform preparation on the entire finite
  free space, including both rooms after closure.
- Reject exchanged mouth labels, assignment of the open central
  volume by a single witness and a false zero inferred from interval
  overlap. Preserve the original searches, native classifier and
  public features. This tests measurement of a given separator.
  Finding the separator is a different experiment.
