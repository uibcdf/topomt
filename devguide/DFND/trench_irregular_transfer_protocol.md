# Transfer end and recess selection beyond straight lattice walls

This experiment under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#38](https://git.uibcdf.org/MolI/topomt/issues/38) follows the
[regular inference panel](trench_end_inference_protocol.md). Test
the frozen unequal-arm bend and an oblique, locally irregular version
of the lateral recess. Leave the public registry intact.

## An exposed bend with two shapes

Reuse the already inferred course from the frozen unequal-arm capture.
It was produced from free sections and receives neither of the two
reference strips. At each end, take a station one probe radius along
the measured course from that endpoint. Use the secant between the
half-radius and one-and-a-half-radius stations as the normal of the
test section. Round the normal components to eighths of their largest
absolute component and snap the station to a 1/4096 nm grid. Treat
that plane as a proposal. Exact checks on the chosen geometry govern
acceptance. If either witness or the cut cannot be located, record the
unresolved end.

Test the two secant-end witnesses for vertical paths to the original
hull opening and check that they lie on opposite sides of the proposed
section. Evaluate the selected patch on the complete strict parent,
including all bypasses. A cut with open witnesses on each side does
not establish an enclosed distal recess at that position. Record the
opening incidence of every piece. Retain the cleft, groove and unresolved
spans on their measured support. No global course direction is supplied.

## A recessed floor atom and an oblique entrance

Use the 233-atom lateral recess. Move the site at $(H,3H,-3H)$ by
$(0,0,H/8)$, where $H=0.25$ nm. This changes the recess floor and
leaves all original hull corners. Apply the exact Cartesian map
$(x,y,z)\mapsto((3x-4y)/4,(4x+3y)/4,5z/4)$ to the complete input.
Scale atomic and probe radii by $5/4$. The altered floor makes this
input geometrically distinct from the earlier recess. The transformed
neck is oblique in the received coordinates. All received coordinates
and three probe radii remain binary-exact.

Select the base parent at the original mouth. Use the same mesh for
the two larger probes and recover enclosed descendants through exact
inclusion witnesses. Propose planes from oriented hull normals tangent
to the single mouth face and source layers in the projection gaps of
the open and enclosed witnesses. A proposal must have no free patch
at the larger probe and one interior positive patch at the base probe.
Check the two retained pieces at the base radius. Do not break a tie
between admissible sections. The inference does not receive the marked
floor site, the transformed neck plane or the reference witnesses.

Score against the exact image of the known neck. The moved atom stays
at distance $H$ from the neck before scaling, so it cannot change the
neck's strictly free patches at these radii. Independently check the
original approach and retained interior points against all balls.
The distal outer faces at closure are covered by the source lattice.
On the modified floor, the furthest point in the moved site's original
tile is at most $H\sqrt{1/2+1/64}$ from its new centre. The fully
blocked neck and covered outer faces certify enclosure of the witness.
For each distal volume use the frozen lateral interval widened by at
most $4R^2 d$ in either direction for the changed ball, where $R$ is
its expanded radius and $d=H/8$. Along lines parallel to its shift,
the one-sided change is at most $d$ per line over a square of area
$4R^2$. Then multiply by $(5/4)^3$. Record the public volume intervals
against these conservative independent bounds.

This transfer covers an irregular wall and an oblique section parallel
to a hull side. It leaves sections with no supporting hull direction,
curved extent recovery and heterogeneous atom radii as separate work.
