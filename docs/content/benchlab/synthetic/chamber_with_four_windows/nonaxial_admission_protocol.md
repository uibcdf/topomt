# Nonaxial chamber admission protocol

The baseline is the near-elbow variant of the four-window chamber. Reserve a
new stepped outlet to test whether valid cuts identify a unique chamber
boundary. Retain the lattice spacing, hull and atom radii of the elbow
control. Replace its turned outlet with the consecutive lattice vacancies
along `(0,0,0) → (2,0,0) → (2,1,0) → (4,1,0)`. Keep the three other arms and
both central cap atoms. The outlet of the step lies on the east hull face.
Use a probe radius of `3/32 nm`, exact coordinates and SciPy/Qhull.

## Choose the candidates

Supply the core, the routes from it and the west, north and south windows.
For the turned arm, use the three fractions `3/8`, `1/2` and `5/8` of its
first straight segment. Orient the stations perpendicular to that segment.
Derive positions from the route. The registered central box is available
only during evaluation. Check all supplied route segments against every
atom and check that the direct core-to-outlet chord of the reserved arm
collides. Locations and axes are supplied observations.

With all four selected planar patches blocked, a candidate must leave a
connected central piece incident to all four blocked patches and to zero
original mouths. Each patch must lead directly to a different remaining
group with exactly one of the four original mouths. Reject a bypass or
incomplete incidence. Preserve every candidate that passes.

The candidate test makes a distinct statement about each connected extent.
For this experiment the three boxes are nested. Check the lower and upper
volume bounds of each center piece against an independent power-cell
calculation on the corresponding box, with width at most `1e-9 nm³`. Match
the complete clipped topology and original opening incidence independently.
Report how much volume the alternatives share and how much they disagree
on. If two accepted volume intervals are disjoint, report an ambiguous
boundary. With no accepted cut, report no supported choice. A sole accepted
candidate would apply only to the sampled cuts. This qualification does not
admit a public `Chamber` entry from supplied or unresolved geometry.

Replay the same inputs in strict Python and Rust with one worker. Compare
scientific records after excluding timing and process provenance. Preserve
the wet and dry graph and public feature inventory through every query.
