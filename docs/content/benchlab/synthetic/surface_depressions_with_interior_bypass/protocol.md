# Separate a surface pass from an interior bypass

Use the declared 13 floor atoms and four small roof sites. All
positions use the same strict spherical probe. The roof sites
complete the box of atomic centers. Verify against their expanded
radii that they leave the floor relief and its proposed routes
untouched. Treat the lower wall as the top envelope of the floor
spheres expanded by the probe. In lattice units its height is
$h(x,y)=\sqrt{25/16-d(x,y)^2}$, where $d$ is distance to the closest
projected floor site. The lattice spacing is one unit.

## Predictions fixed before DFND

The two holes at $(\pm1,0)$ are local minima at height $3/4$.
Any wall route between them crosses the plane $x=0$. On that
plane $d\le1/2$, with equality only at $y=\pm1/2$. The minimum
crossing height is $\sqrt{21}/4$. Paths along $y=\pm1/2$ and their
connections to the two minima attain that height on the wall.
Retain both tied passes.

Cut the positive-clearance space at $z=73/64$, $z=147/128$ and
at the full hull height. On the common section $x=0$ those caps
give zero, two and one positive-area apertures, respectively.
The section is a separating plane. A closed section at the lower
cap excludes every finite connection under that cap. Use exact
segment predicates on the lifted two routes to show that both
passes connect the basins under the higher cap. Keep the cap
distinct from the physical hull and from a catalogue mouth.

Compare with a third polyline in $y=0$. It uses the same lifted
basin centers, rises around the central expanded ball and rejoins
without meeting either low aperture. Verify every segment and
bound its 3D length. At the higher cap every connecting route has
at least one crossing with $|y|>\sqrt{25/16-(147/128)^2}$ and
$z>\sqrt{21}/4$. The sum of straight distances from that crossing
to the two fixed lifted centers yields a lower bound for all
routes under the cap. This bound and the traced bypass length
must be disjoint with the bypass shorter.

## Native comparison

Use SciPy/Qhull for the full mesh and compare the strict Python
and Rust clipping backends with the same source IDs. Check the
full region and opening inventory independently with power cells.
On the full graph report finite passage and a minimum-hop sequence
between the lifted basin centers. Retain the actual patch and
region IDs along each verified route and the section apertures
associated with its $x=0$ crossing. Use positive spherical wall
support on both sides of each pass and at each basin anchor.
Keep mesh-local depth and patch IDs with the original mesh. The
capped sections and known wall geometry are spatial measurements.

Run stages serially on one idle-priority CPU with single-threaded
numerical libraries, 4 GiB virtual memory, 120 CPU seconds and
135 seconds elapsed per process.
