# A blind side arm and a return passage with the same two mouths

Use the full atomic-center hull of the versioned 7 × 7 × 3 lattice.
Atom IDs index all lattice sites in lexicographic order, including sites
that become vacant. Removing the sphere at the right gate changes the blind
case into the rejoined case. The remaining atoms, probe radius, reference
positions and section plane stay fixed. Work in lattice units of 2.5 Å.
The probe radius is 0.9375 Å and the atomic radius is 1.25 Å.

Before running DFND, verify the complete connected finite volumes and
boundary openings using the independent all-atom power-cell checker.
Locate west, east, the two roots, both gate centers and the distal witness
at (1, 2, 0). Both main cases should have one connected volume reaching
only the two named mouths. The distal point should remain free when one
or both gates close. Check its connection to each mouth in every state.

Partition the entire plane at y = 1 into half-spacing squares in x and z.
An occupied site covers its square. At a vacant gate, verify that its four
in-plane axial neighbors are occupied. Within that square the distance
to the closest obstacle decreases radially towards the boundary, so the
free patch containing the axial witness is connected. Verify continuous
axial routes against every expanded atom and rule out shortcuts across
diagonal contacts of vacant voxels. Test one left window in the blind
model and two windows in the rejoined model. Closing the left gate should
isolate the distal point in the blind model and leave a right-hand route
in the rejoined model. Closing both should leave the original two-ended
main passage intact.

In the blind model, removing the closed half-spacing cube about the left
root should separate the west arm, the east arm and the branch containing
the distal point. In the rejoined model, remove a cube at each root.
Expect the two exterior arms and two interior corridors joining the two
roots. Verify a winding of magnitude one for the circuit formed by the
two axial paths about the covered vertical column at (0, 1). These
references establish the intended incident arms independently of DFND.

Examine the unmodified strict DFN with each available backend, starting
with the blind case. Record public feature and mouth ownership, the
memberships of all named points, and the effect of blocking the left
gate on the distal witness. Evaluate the existing mouth-based route
choices using only the original graph, including seams. For each entrance
record which regions can reach the opposite mouth without retreat.
Measure the support of simple mouth-to-mouth paths on the undirected
graph and compare the distal witness afterwards. Record the number of
local junctions that the existing criterion actually identifies and any
inapplicable estimator or unavailable public motif. The physical reference
geometry and the distal coordinate are held out of detection. Discuss any
discrepancy before changing DFND or its public feature assignments.
