# Check junctions and arms in a physical partition

Use the frozen Y, paired forks and four-arm crossing with their
existing probes and hulls. Keep every registered graph cut that
passes its terminal and degree checks.

For the Y, use the common limiting planes checked against the three
terminal openings. Compare the volume of the central connected
piece with each retained graph separator. Include both excess and
missed volume. Report cap-to-mouth incidence independently of
central-extent error.

For the lattices, partition the vacant voxels using the independently
checked face-neighbor graph. Entire occupied voxels are covered by
expanded spheres. Clip each vacant voxel to the hull and sum its
free volume by role. A junction can meet several arms and an
internal corridor can meet two junctions. Keep a single terminal
on each arm. Require these spatial parts to account for the complete
free volume and every region's volume on the original mesh.

Measure the intersection of each graph assignment with the physical
part carrying the same role. Keep alternative cuts and report how
much they misassign. Also report the smallest misplaced volume
obtainable with any whole-region assignment. Do not require the
reference voxel boundaries to be unique physical transitions.
