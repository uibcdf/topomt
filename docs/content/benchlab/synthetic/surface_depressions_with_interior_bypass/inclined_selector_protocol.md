# Recover the position and lean from wall support

Search the plane family `x + s z = c` using the two basin
witnesses and the height window. Withhold both `s` and `c`.
Take the positive-area wall sites of the finite DFN component
shared by the witnesses. Use distinct-height pairs to propose
planes and coalesce equal rational proposals. Keep planes
separating the witnesses throughout the window.

For a proposed plane, use the co-planar wall sites alone to
certify full transverse coverage at the bottom of the window.
For each candidate that passes, sweep with all sites and test
witness membership in the full horizontal sections. Require
at least one sampled gap in the shared basin region. Retain
all verified planes and record candidates that fail support
or section checks. Keep isolated line gaps in the diagnostics.

Run the search on the two inclined columns with known
references and on the vertical displaced control. Reserve
an additional column with the opposite lean and a new offset.
Check the reserved witnesses have strict clearance throughout
the height window before running the search. For that column,
independently compute the registered sphere
contacts and thin-slab connectivity. Also test the yawed wall
as a control outside the prescribed plane family. Compare
Python and Rust clipping on the SciPy/Qhull mesh.
