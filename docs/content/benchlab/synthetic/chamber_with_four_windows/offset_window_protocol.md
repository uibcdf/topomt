# Offset the passage in the east window

The [blind branch](blind_flank.md) changed connectivity outside the chamber.
Move the opening within the east window to test which regions compete
where the chamber joins the arm.
{download}`Registered geometry and probe radii <offset_window_input_v1.json>`

## Geometry and physical acceptance

Use the long straight arm as the paired control. Translate the eight
atoms around its east aperture by 0.625 Å north, parallel to the
window plane at `x = 2.5 Å`. Keep the radii, atom IDs, hull and
the six planes of the central box. Only the east-window ring moves.
The north and south windows share atoms with this ring. Their passage
and closure must be checked as well. The original four terminal
landmarks stay fixed.

At 0.9375 Å, check that the original axial east-window point is
obstructed and that the new one at `(2.5, 0.625, 0) Å` lies in a
strictly free path from the chamber center to the east mouth through
`(5, 0, 0) Å`. Check one connected open hull interior with four
distinct mouth patches and one connected central clipped interior
with four distinct window patches. Place the east window's anchor
at the treatment's aperture. Compare the volume inside the same
physical box in both structures. The translation changes sterics
near its east edge.

At 1.328125 Å and 1.40625 Å, independently verify the closure of the
full central boundary. Use the same three probe radii in the straight
and displaced cases. Record whether a central component survives and
which finite components belong to it. Preserve any failed qualification.

## Predictions and scoring

Freeze Python and Rust predictions with the original straight-arm
calibration before measuring the physical reference. The estimator
sees the DFN and probe schedule. Keep the physical windows, anchors
and volume reference out of its selection.

Score the two relative-profile policies and the union of regions added
by including equal votes. Record interior and exterior volumes of
every initial hop tie and retain ambiguous allocations. Compare the
treated and control graphs and locate the window anchor and the tied
regions when the native support permits. A positive lower bound on an
equal vote's exterior volume demonstrates an inclusion cost. Report
missed chamber volume as well. A result with no equal votes does not
test their inclusion cost. The public decision remains under
[TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
