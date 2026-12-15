# Dry components and physical exclusion on the lattices

**15 December 2026, under [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
The [primary protocol](../../docs/content/benchlab/synthetic/pathological_jittered_cube/dry_protocol.md)
in `6e755ab` separates the original exploratory observations from the
checks of dimensions, coverage, source correspondence and nesting.

## Additional control after measuring the dry fraction

The first integration found 0.056119 Å³ of fully dry tetrahedra within
955.94 Å³ excluded from the displaced small-probe hull. This motivated
a second control. Keep the original four cases, probes and mesh rules.
Test the hypothesis that the **physical excluded set** stays connected
in each case, even when the dry graph has zero or several components.
Check that the displaced small-probe dry supports come from straight
lines of nominal sites. Measure the whole excluded set's principal
spreads to compare with those of the dry tetrahedra.

In the center hull the excluded set is the union of closed expanded
balls clipped to the hull. A pair intersects exactly when the center
distance is at most the sum of expanded radii. A common point can be
chosen on the center segment, which is inside the convex hull.
Each clipped ball is connected. Traverse this overlap graph and
retain the source IDs. Compare against strict overlap as a check for
connections supported only by tangency. Counts refer to the fixed
probe. They say nothing by themselves about the number of exits.

For the union's ten moments subtract the already bounded free moments
from the exact moments of the complete hull. Use the independently
reconstructed hull facets and an interior apex for the hull integral.
Verify the total volume and compare all ten moments against the sum
over the strict mesh. Keep the resulting dimensions separate from
those of any individual bank. These additional checks leave the
classification question open.
