# Do incoming branches favor the center or the next span?

Use the [terminal pair](terminal_control.md). E1 and N1 lie between
the first two sampled restrictions in their arms. Each is a separate
branch at 137/1024 nm. Measure both on the strict open DFN at 3/32 nm.
Repeat at a second branch-defining probe of 139/1024 nm. Use that
second probe to transfer the same measurements to the earlier model
with a wider internal north restriction. Its N1 has already joined the
center at 137/1024 nm. The three constructed geometries are known.
This is a test of a proposed descriptor on those controls.

## Fix the source and targets before scoring

At each larger probe identify the finite components containing the
origin, the first span midpoint and the next outward midpoint along
the same arm. Use positions 0, 3.75 and 6.25 Å. Require distinct
components. Compare their membership against the independent all-atom
validator. Map every larger-probe region to the open region containing
its witness on the same tetrahedron. Keep all disjoint regions on a
carrier separate. A footprint is the set of these open parents for one
component. Flag any overlap among the three footprints as unresolved.

Use the free volume at the larger probe in the first span's fixed
box (transverse half-width 1.25 Å) to start the walk. Require one
connected free piece in the box and positive volume. Assign its
volume to the containing open nodes using the larger-probe carrier
partition, verifying conservation against independent clipped volume
bounds. Stop if a larger-probe carrier needs a split the integral
cannot allocate. Compare this preparation with equal weight per
distinct starting open node with positive volume.

## Compare local contact and first passage

Count direct free crossings from the first footprint to each target
on the open DFN. Also bound the strictly free area inside the fixed
square on each end plane at 2.5 and 5 Å. Compare inward with outward
area using disjoint interval bounds. The planes are fixed spatial
diagnostics. A plane can cut a node and need not coincide with its
graph transitions.

Each walker chooses uniformly among the open node's free crossings.
Count parallel patches separately and each coplanar seam once.
Stop on first entry to either target footprint, or on crossing any
hull patch. Keep all other finite paths. Compute the three exact
hitting probabilities and check the result with the sparse first-exit
solver. The oracle for geometry does not validate this stochastic law.

Compare the unconditional probabilities of reaching the center and
the next span. Call the preference inward only if the lower bound for
the center exceeds the upper bound for the next span, and analogously
for outward. Preserve ties and conflicting preparations as unresolved.
The proposed classifier takes a reproducible inward preference to mean
chamber membership and outward preference to mean arm membership.
Require agreement across the two preparations, paired terminal edits
and available defining probes. Score E1 and N1 separately against the
registered chamber after measuring them. Report per-node heterogeneity
and the outcome on the wider-interior transfer even if the rule fails.
No fit, post hoc reversal, or automatic registration in Topography.
