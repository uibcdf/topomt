# The matched lattice bend

Fill the two sites of the shortest arm of the
[unequal-arm junction](../unequal_arm_junction/index.md). Keep the
remaining atoms, probe radius and two mouths fixed. This gives a
right-angle bend with legs of 10 and 7.5 Å.

The independent reference finds one connected free region with
two outlets. Removing the voxel that contains the turn leaves two
pieces with one outlet each. Both strict DFND backends find one
`Channel` with two `Mouth` features and 41 internal regions.

The terminal-triple selector requires three openings. It abstains
on this bend. The two-arm reference establishes why no third
terminal corridor should be assigned here.

{download}`Shared input <../unequal_arm_junction/input_v1.json>` ·
{download}`Reference and observation <../unequal_arm_junction/observations_v1.json.gz>`

The [terminal incidence study](../unequal_arm_junction/incidence_gate.md#displace-the-junction-and-narrow-one-arm)
records the two-mouth bend as a negative control for the three-arm check.

The [corridor geometry study](../branched_tube_y/corridor_core.md#transfer-to-other-junctions)
uses this bend as its two-mouth abstention control.
The [turning-route study](../unequal_arm_junction/turning_routes.md)
repeats the control with routes allowed to bend.
The [side-arm study](../channel_with_blind_side_arm/inferred_roots.md)
also abstains when the two approaches cannot define a straight main axis.
