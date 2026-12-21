# Can a route follow a curved arm to the junction?

We bend one arm of the unequal fork while keeping the junction site
and the other two arms. In the west variant the bend is inside the
arm. In the north variant the passage takes a sideways step at a
different location. At a probe radius of 0.9375 Å, the independent
reference confirms three distinct openings and checks where the
corridors meet. We also repeat the west variant at 1.09375 Å.

The earlier straight-inward fit abstained on the west bend.
Here we connect geometrically available positions with short
segments that the probe can actually traverse. We look for a point
close to the shortest routes between all three mouths. The two
searches allow additional chords of up to three or six probe radii.
The point is proposed before it is compared with the reference.

| System | Probe radius (Å) | Distance to the reference center (Å) | Independent location check |
| --- | ---: | ---: | --- |
| West dogleg | 0.9375 | 0.722 | Inside the reference voxel |
| North dogleg | 0.9375 | 0.722 | Inside the reference voxel |
| West dogleg | 1.09375 | 0.722 | Inside the reference voxel |
| [Three-arm Y](../branched_tube_y/corridor_core.md) | 2.35 | 3.222 | Outside the 2.5 Å distance budget |
| [Matched two-mouth bend](../matched_lattice_bend/index.md) | 0.9375 | — | No three-mouth candidate |

The two chord budgets select the same point within each three-mouth
case. In both doglegs the polyline to the curved arm passes every
segment clearance check. A direct segment from that mouth to the
center intersects an expanded atom. On the Y, the earlier centered
transects give a better location at 0.144 Å. The shortest-route
criterion can favor a point away from the physical junction even
when all its routes are traversable.

## How much space belongs to the junction?

We walk outward along the three predicted routes and place a
transverse section in each at 0.9375 Å or 2.8125 Å from the selected
center. Each set of cuts must leave a connected center meeting
three separate arms, with one original mouth per arm. The center
must contain both the candidate location and the reference point
on these cases.

| System | Distinct valid extents | Common volume (Å³) | Volume assigned by only some cuts (Å³) |
| --- | ---: | ---: | ---: |
| West dogleg, 0.9375 Å | 4 | 4.670 | 4.723 |
| North dogleg, 0.9375 Å | 4 | 4.638 | 6.163 |
| West dogleg, 1.09375 Å, fresh cuts | 2 | 2.816 | 1.727 |

For the larger west probe we also left the four original sets of
planes in place. Both near sets still pass, with losses of 1.870
and 1.991 Å³ of probe-center volume. Both far sets lose their selected
west-arm section. The three original openings persist, and
recomputing the stations produces a valid far cut at the new
radius. The two chord budgets then define the same near extent
and the same far extent.

These measurements distinguish locating the junction from choosing
how far it extends into each arm. They support retaining the common
core and the range of admissible extents during the study.
A physical rule for selecting a unique boundary remains open.

The [public channel query results](../branched_tube_y/junction_decision.md#junctions-with-three-exterior-mouths)
reproduce the center and accepted extents for all three dogleg controls.

[Protocol](turning_routes_protocol.md) ·
{download}`West dogleg <turning_routes_west_v1.json.gz>` ·
{download}`West dogleg at the larger probe <turning_routes_west_larger_v1.json.gz>` ·
{download}`North dogleg <turning_routes_north_v1.json.gz>` ·
{download}`Y control <../branched_tube_y/turning_routes_v1.json.gz>` ·
{download}`Two-mouth bend control <../matched_lattice_bend/turning_routes_v1.json.gz>`
