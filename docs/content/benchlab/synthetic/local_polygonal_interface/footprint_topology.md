# Connectivity and holes of projected footprints

At a probe radius of 15 Å the controls have a dry center hull.
Each uses declared coplanar subfootprints at $x=-1/8$ nm and a
facing rectangle at $x=1/8$ nm. Read topology from the union at
the midplane after clipping the supplied convex parts.

| Control | Area in nm² | Closed components | Components joined by segments | Holes |
| --- | ---: | ---: | ---: | ---: |
| Two strips with a gap | $1/4$ | 2 | 2 | 0 |
| Overlapping strips | $1/2$ | 1 | 1 | 0 |
| Rectangle and triangle meeting at one point | $5/8$ | 1 | 2 | 0 |
| Four strips around a square hole | $3/4$ | 1 | 1 | 1 |

The point-contact fixture has a rectangle of area $1/2$ nm²
and a triangle of area $1/8$ nm². The triangle meets the middle
of the rectangle's edge at $(0,0,0)$ nm. The connection counts
in the closed union and has zero length.

The ring occupies the outer square $[-1/2,1/2]^2$ except the
open square $(-1/4,1/4)^2$ in the $yz$ plane. The outer square
has area 1 nm² and the hole has area $1/4$ nm². Overlaps near
the corners belong to the union once. A single convex envelope
for the same participant atoms fills the hole.

The [public reader](../../../user/reading_topography.md#read-the-topology-of-a-projected-footprint)
reports polygon memberships in both component definitions and
the number of bounded holes in the projected plane.

```bash
python -m devtools.benchlab.local_polygonal_interface --footprint-topology /tmp/footprint_topology.json.gz
```

Download the {download}`point-contact PDB <footprint_point_contact.pdb>`,
the {download}`ring PDB <footprint_ring.pdb>` and the
{download}`exact receipt <footprint_topology_v1.json.gz>`.
