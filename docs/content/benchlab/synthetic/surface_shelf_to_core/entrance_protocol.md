# Separate the prescribed approach from the exterior opening

Reuse the [three shelf geometries and original landing paths](protocol.md)
at both original probe radii. Keep the hull, atoms, wall layer and
coordinates fixed for each comparison. Units here are lattice units
of 2.5 Å. Denote the outward displacement of the right bank by $s$.

## Two different restrictions

The two supplied entrance stations have $x=3/4+s$ and $y=\pm1/2$.
Test the following predictions on the attached shelf first, then the
detached shelf, then the flat control.

* Block only crossings of this plane at height $z\le5/4$. A
  straight crossing at $z=3/2$ with vertical legs at the shelf and
  target should connect both sides above the restriction. Check
  every segment against every atom. This is a test of unrestricted
  access. Retain the original wall-layer comparison separately.
* Block the whole connected free section selected by either station.
  Expect a single portal connecting two pieces. The shelf and target
  should separate inside the hull. Each piece should still have
  access to the **same original opening**. Check independent vertical
  exits to $z=3$ on opposite sides. A path through the ocean cannot
  supply an interior bypass.
* Fill the core. At the former coordinates the point must be excluded.
  Test the section at the same horizontal stations lifted to the new
  surface, using the raised right site as a geometric control only.
  Expect the same separation and direct exits. A separating section
  alone cannot identify a recess.

Floor atoms reach at most $5/4$ and roof atoms reach down to at least
$5/2$. Every free interior point can move vertically to $z=3/2$,
on its own side or in the cutting plane. This gives a connected
crossing and a connected interior on each side. Use the independent
finite validator to check original patch incidence and the exact
all-atom segment checker for the routes. Record where the restriction
and wall-layer conditions differ.

Compare with the public DFND section, route and point results in
strict Python and Rust on the SciPy/Qhull mesh. Require the original
face-adjacency capture and a separate positive-area dry capture,
with one worker and zero size filter. Preserve the wet findings and
check dry records within each policy. A supplied station, a portal
and a physical hull opening have different roles. No automatic
entrance choice or classification change follows from this test.
