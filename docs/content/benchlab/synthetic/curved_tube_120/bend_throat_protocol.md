# Refine competing narrow sections of the bend

Use the existing all-atom-checked route at 1.4 Å and its registered
sampled planes. Rank areas only on the connected planar piece
containing the route station. Keep every possible minimum whose lower
area bound is at most the smallest upper bound in the sampled set.

For both secant half-spans, add the midpoints between the coarse
minimum candidates and their immediate neighbors. Measure both scales
at the same new positions, even if a position was suggested by only
one scale. Independently check the planar piece, its 3D component and
its original mouths. Recheck that each plane crosses the route once
in the selected piece. Record all attained minima and retain
disagreement in position across secant scales.

Compare these sampled area minima with the minimum all-atom clearance
of the entire polyline. Record every tied clearance position and its
limiting atom IDs. The comparison tests two distinct geometric
observables on a fixed route. A sampled minimum supplies a candidate
section, and a route clearance is conditional on that path. Neither
test requires that a section be a separator between the mouths.
