# Locate a three-mouth core along routes that can turn

Build a finite visibility graph from the strictly free interior vertices
of the native clipped power cells. Add the original DFND region and
interior crossing witnesses that are inside the hull, and one
free native patch witness at each selected physical mouth. Keep clear
power-cell edges and add clear chords of length at most three or six
probe radii. Evaluate each segment against all expanded atoms. Other
mouths are endpoints only and cannot be intermediate vertices. The
trial graph is a finite representation of the physically accessible
component.

Find shortest paths by physical length on each graph. At every interior
vertex, compare the length through that vertex with the direct graph
distance for each mouth pair. Minimize the greatest excess, then the
sum of the three distances from the candidate to the mouths. Report
all tied positions. Positive edge weights use a consistent outward
length rounding for the finite graph, and report actual route lengths
with bounded square roots. This is optimization on the supplied graph.
Check the resulting routes and the original mouth ownership against
the independent geometric reference. Reference landmarks enter only
after proposal.

Test the west dogleg at its original probe and at 7/64 nm. Use a
reserved north dogleg constructed by replacing the north segments of
the unequal fork with (1,-1,0), (1,0,0), (2,0,0), (2,2,0). Keep the
west and upper branches and the original reference voxel. Verify the
reference independently at the original probe. Retain the two-mouth
bend as an abstention and use the Y at 2.35 Å as a localization control
against the previous wall-centered fit.

For each accepted route triplet in the doglegs, take transverse
sections at 3/32 and 9/32 nm of route length from the selected point,
measured separately toward each mouth. Use the secant of the crossed
segment. Recheck the actual cuts, the terminal incidence, the
containment of the predicted point and the reference voxel's center.
Measure the common support and disputed volumes of the admitted
pieces at each radius. At the larger radius also replay the surviving
nominal-probe planes at their original positions. Track their volume
and incidence with fixed physical planes, alongside the independently
selected planes for the new radius.

Keep failed candidates, scale sensitivity and all defensible extents.
The accepted point and its checked routes are evaluated on the
parent. Replay strict Python and Rust captures on the same
SciPy/Qhull substrate and retain the exact reference identities.
