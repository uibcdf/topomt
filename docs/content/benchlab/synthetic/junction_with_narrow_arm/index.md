# A junction with a constriction in one arm

Start with the [unequal-arm junction](../unequal_arm_junction/index.md).
Enlarge four wall atoms at x = −5 Å on the west arm. Keep the atomic
centers, outer openings, junction and 0.9375 Å probe fixed. The changed
balls miss the central reference voxel and all three opening faces.

The constriction reduces the free area in its plane from
**0.4059–0.4202 Å² to 0.00610–0.00773 Å²**. These outward rounded
bounds enclose the areas of the complete plane sections. At x = 0 Å,
the measured bounds are identical. The constriction section has one
connected, free piece. The axial path remains open, and the independent
whole-hull check finds one connected volume with three openings.

## Does the constriction move the inferred junction?

Both DFND backends reproduce the original graph separator and the
same three arms. The mean of the thinned cut remains 1.02 Å from
the construction point. All six spatial reconstructions preserve their
three cap planes. In the west arm, the inferred cap stays 5.5 Å from
the constriction plane. The missed and excess volumes relative to the
reference voxel also agree with the original results.

Choosing the smallest of the six measured areas would select the
constriction deep in the arm. The graph and cap results track its
connection to the junction. The observations concern these fixed
sections and this probe.

The [public qualification](motif_qualification.md) uses the narrowed
arm as a transfer case, alongside a rejoining route and a tube near
closure.

{download}`Intervention <input_v1.json>` ·
{download}`Reference and predictions <observations_v1.json.gz>`

The [terminal incidence study](../unequal_arm_junction/incidence_gate.md#displace-the-junction-and-narrow-one-arm)
replays the same two central extents after narrowing the west arm.

The [corridor geometry study](../branched_tube_y/corridor_core.md#transfer-to-other-junctions)
checks whether the fitted approaches still meet at the physical junction.

```{toctree}
:hidden:

protocol
motif_qualification
```
