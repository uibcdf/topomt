# A junction with unequal arms

A spherical probe of radius 0.9375 Å travels in three perpendicular
passages. Their shared junction is displaced from the center of the
atomic lattice. The distances from the junction to the three openings
are 10, 7.5 and 5 Å. Filling the two sites of the shortest arm gives
the [matched bend](../matched_lattice_bend/index.md).

The independent reference checks every axial segment against all
atoms and verifies the free region and the three physical openings
inside the hull. Removing the closed voxel at the junction leaves
three corridors with one opening each. The portion of free space
inside that 2.5 Å-sided voxel serves as the reference for volume.

## Where do the arms meet?

DFND recovers one `Channel` with three child `Mouth` features and
48 internal regions. The graph-only selector locates the junction
from the three opening incidences. Both thinning orders select the
same three regions. Their mean witness is 1.02 Å from the construction
point. The farthest witness is 1.44 Å away. All three arms retain
their own opening.

We also reconstructed a central region between three transverse
sections. Each outward cap reaches its own opening and the central
region is connected. The shorter spacing places its sections closer
to the reference on this system.

| Candidate | Missed volume (Å³) | Extra volume (Å³) | Sum (Å³) |
| --- | ---: | ---: | ---: |
| First graph cut | 0.493 | 0.943 | 1.436 |
| Either thinned graph cut | 0.518 | 0.518 | 1.036 |
| Sections every 0.5 Å from either thinned cut | <0.000001 | 2.734 | 2.734 |
| Sections every 1.0 Å from either thinned cut | <0.000001 | 2.968 | 2.968 |

The spatial cuts contain essentially all of the reference volume,
along with additional parts of the arms. The thinned graph cuts
give the closest match by summed volume error. This comparison uses a
reference voxel fixed by the construction. Where the junction ends in
a general tube still depends on the criterion used to assign its extent.
Python and Rust reproduce the same graph and results.

The [narrow-arm intervention](../junction_with_narrow_arm/index.md)
tests whether the smallest transverse area of a distal constriction
can displace these cut planes.

The [terminal incidence study](incidence_gate.md) checks whether each
opening has a separate arm and whether those arms meet the same
center. It compares two candidate extents and tests the graph witness
against the independent construction origin.

{download}`Atomic input for both systems <input_v1.json>` ·
{download}`References, predictions and interval scores <observations_v1.json.gz>`

The [corridor geometry study](../branched_tube_y/corridor_core.md#transfer-to-other-junctions)
transfers from the Y and adds a reserved arm with an interior dogleg.
The [turning-route study](turning_routes.md) follows two differently
placed bends and compares candidate junction volumes across probe radii.

```{toctree}
:hidden:

protocol
incidence_gate
incidence_gate_protocol
core_witness_protocol
turning_routes
turning_routes_protocol
```
