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

## Recover individual boundaries and islands

Add a narrow vertical strip across the ring. Its $y$ range is
$[-1/16,1/16]$ nm and its $z$ range is $[-3/8,3/8]$ nm.
The strip connects the sides above and below the central square,
leaving two holes of widths $3/16$ nm and heights $1/2$ nm.
Place a separate island in the left hole with $y$ range
$[-3/16,-1/8]$ nm and $z$ range $[-1/16,1/16]$ nm. It occupies
$1/128$ nm². The two bounded parts of the complement therefore
have areas $11/128$ and $3/32$ nm².

The report recovers four oriented walks for the outer boundary,
the two bounded holes and the island. The island belongs to the
left hole. In the earlier point-contact control, the outer walk
visits the contact vertex twice and encloses no hole.

```bash
python -m devtools.benchlab.local_polygonal_interface --footprint-boundaries /tmp/footprint_boundaries.json.gz
```

Download the {download}`two-hole PDB <footprint_two_holes.pdb>` and the
{download}`boundary receipt <footprint_boundaries_v1.json.gz>`.
