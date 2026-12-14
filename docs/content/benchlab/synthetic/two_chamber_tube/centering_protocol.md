# Predictions for centering a probe

## What counts as improvement?

Use the [original routes](axial_path.md) without changing the DFN or
the probe. Keep both endpoints fixed. Measure the signed limiting
sphere radius over every complete segment. Accept a trial only on a
strictly resolved increase over the incumbent and proof that the paths
can deform into one another inside the same free passage. Keep ties
and all failures. A maximum at every station does not guarantee the
best route.

1. Start with the two four-ring models and both meshes at their
   starting probe, 2.15 Å. Check the four ring planes and the three
   halfway planes. The exact center of every section is on the known
   axis. Include a displaced seed in the second ring, 0.01 Å away
   along one transverse coordinate. Expect the recovered radius to
   agree with the analytical maximum within 0.001 Å and the axis
   itself to need no correction.
2. Use the 1.4 Å bend. Start with the eight-segment distance proposal
   after the two endpoints have been matched. Hide the interior of
   the supplied route. Try the seven interior vertices, then insert
   the midpoint of every original segment. For both spacings use
   secants spanning one and two neighbors on either side, clipping
   the index range at the ends. Round each secant component to the
   nearest multiple of $2^{-30}$ nm before defining its normal plane.
   Keep the actual seed positions exact. Record the physical spacing.
3. Expect at least one feasible, improved path. Compare against
   the previous 1.83188 Å limit and the supplied 2.75288 Å bend only
   after selection. Inspect the location and limiting atoms again.
   The supplied curve is a feasible comparison, with no optimality
   claim. Separately repeat the original eight-segment, one-neighbor
   experiment with the original exit witnesses. Its fixed exit
   already caps the radius at about 1.76424 Å.

## Search and safeguards

In each plane start from the seed with an orthogonal square of nominal
half-width 4 Å. Use rational axes scaled to unit length from below
with relative error below $2^{-24}$. Bound every atom's distance over
a rectangle by its farthest corner. Subdivide the rectangles with
the highest remaining upper bounds, using at most 4096 splits and
18 levels per station. Keep the unresolved upper bound when the
budget runs out. Track the remaining possible maximizers, including
ties. Use a radius gap of at most 0.001 Å.

Prove a straight free connection from the old point to the proposed
point in the plane. Check the perimeter against the hull and the
expanded atoms to distinguish a bounded aperture from a local
window. An obstructed connection, unproved perimeter or unresolved
gap excludes the trial from selection. Include negative controls
for these cases and for a wall between two individually clear routes.

Check the complete polyline for strict clearance from every atom.
Test the triangular strip between old and new paths, including its
interior. Retain the seed if all trials fail. Verify the chosen
route in both directions on the strict Python DFN, including the
original opening IDs and component. Preserve the 3 Å abstention.
A second curved system, moving endpoints and public feature decisions
are outside this first refinement experiment.
