# Matched tests of loss of fit and loss of escape

Build a cubic lattice of spacing `1/4 nm`. Use lattice indices
`-2…2` along x and y and `-1…2` along z. Number the sites
lexicographically before removing `(0,0,0)`, `(0,0,1)` and
`(0,0,2)`. Keep the complete floor. The atoms have radius
`1/8 nm`. In the matched model enlarge only the four cardinal
atoms immediately around the missing site in the top plane
to radius `9/64 nm`. The center hull and atom IDs remain fixed.

Use two fixed centers, `(0,0,0)` and `(0,0,1/8)` nm. Use
probe radii `3/32`, `7/64`, `15/128`, `1/8`, `17/128`
and `5/32 nm` in both variants. Contact is excluded from the
free-center region.

## Independent prediction and checks

The top plane has one vacant lattice site. Outside its square
of half-width `1/8 nm` a nearest grid point is occupied, with
distance at most `1/(4√2) nm`. Inside the square a nearest
cardinal atom is at distance at most `1/4 nm`. The other hull
faces have complete planar grids. This covers the entire
boundary when the expanded cardinal atoms reach `1/4 nm`.
The axial path to the hull is strictly free below that threshold.
For the probes in this study the ordinary expanded radii
already cover the occupied planar tiles. Thus the collar model
closes at `7/64 nm` and the uniform model at `1/8 nm`.

At the lower center the fit limit is `1/8 nm`. At the
interlayer center it is `(√5 − 1)/8 nm`. The interlayer center
must remain free and enclosed when the lower center has been
excluded. At `5/32 nm`, a nearest lattice layer is at most
`1/8 nm` away and contains a suitable occupied site at
horizontal distance at most `1/4 nm`. The expanded radius
exceeds `√5/8 nm` even for the smallest atoms and covers the
whole hull.

Check all six radii at the two anchors. Independently enumerate
the finite components and boundary patches at `3/32`,
`15/128` and `17/128 nm`. At `15/128 nm` also check the
whole-hull and per-component center volumes to a width of at most
`1e-9 nm³`. Compare the same strict DFND captures with Python
and Rust. From the public feature ID read its owned physical
openings and center volume. Retain any additional enclosed
components after the split, and verify no registered features
at full exclusion. Report how each observation bears on
classification within this geometry and probe range.
