# How much of the physical side arm does a depth group contain?

Use the transverse plane already fixed in the [atomic protocol](protocol.md).
At the 0.9375 Å probe, call the strictly habitable space above $y=2.5$ Å
the distal part for this comparison. The space below the plane is the
trunk side. The plane itself has zero volume. This convention makes a
spatial question measurable on the fixture. The earlier whole-plane and
whole-hull certificates determine how this space connects to the exterior.

Compare five gate states from the same lattice. Open the left narrow
window, the left wide window, the right narrow window, both narrow
windows (return passage), or neither window (enclosed control). The two
records of the plugged geometry represent a single control. Use the original
strict region IDs, source atoms and probe. Check the public depth groups
against the frozen Python and Rust graphs before using the landmarks.

For each region $i$, bound its habitable volumes $U_i$ above and $L_i$
below the plane by clipping its tetrahedron and integrating against all
expanded atoms. Verify single-region ownership of each wet tetrahedron,
disjoint interiors, and reconciliation with a separate integral over each
entire half and over the unsplit hull. Retain outward bounds in nm³. The
absolute volume comparison budget is $10^{-9}$ nm³ (one millionth of an
Å³). Record exact zeros separately whenever the bounds allow them.

On every cut of the public bottom-up tree, find the group containing
**all** carriers of the preselected distal point, if one exists. For
that group $G$, report the upper volume captured, upper volume missed,
lower volume included, and the fractions of the physical distal volume and
of the selected volume accounted for by the overlap. Retain every eligible
cut and its original members. Evaluate the simple-through-route complement
on the same measures. For an enclosed tip compare the separate component
directly, since it has no distance to the ocean.

Finally compute the lowest volume error possible for **any** union of
entire regions on this DFN. For each region, including it adds $L_i$ to
the error and excluding it adds $U_i$. Summing the smaller value gives
the minimum symmetric-difference volume. A positive lower bound shows
that even an unrestricted binary assignment cannot reproduce the section
exactly. Compare it with the smallest error among the measured depth
groups. Both minima use the known section for evaluation. Choosing a
threshold for another geometry requires separate evidence. A public blind-arm motif and its
definition remain open for discussion in [#179](https://git.uibcdf.org/MolI/topomt/issues/179).
