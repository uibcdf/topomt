# Transfer the connection rule to two displaced windows

Start from the frozen long-arm four-window chamber. Keep its atom
IDs and full hull. Displace the eight atoms surrounding the east
window by 0.390625 Å north and the eight around the west window by
0.546875 Å south. Enlarge one atom at the west window from 1.25 Å
to 1.328125 Å. Both displacements act along the y direction. This
case changes two apertures on opposite sides and gives one of them
unequal atomic radii.

At 0.9375 Å look for a free path from the center to each exterior
mouth. The east and west paths pass through the corresponding shifted
window centers and return to the original axes past the windows.
Require one free component with four distinct windows in the central
box and one full-hull component with four distinct mouths. Separate
enclosed voids outside the box can coexist. At 1.328125 Å and
1.40625 Å check for one sealed central void. Keep the reference box
and landmarks from the long-arm study except for the shifted aperture
anchors. Report the measured outcomes if these conditions fail.

Use the frozen mouth-profile calibration from the earlier study. Run
the [connection sweep](../chamber_with_four_windows/closing_connections_protocol.md)
with step 1/1024 nm and the same
[one-step midpoint refinement](../chamber_with_four_windows/closing_connections_refinement_protocol.md)
for excluded regions with touching intervals. Freeze the original
support, both sweeps and the connectedness of the candidate before
scoring. The references supply the independent geometric tests and
volume measurements. The selection uses the native mesh, the probe
schedule and the previously specified graph rules.

A successful transfer needs a qualified physical geometry, matching
native closed lineage, an original support and a connected refined
support with a certified decrease in total error. Total error is
missed volume inside the box plus included volume outside it.
An already optimal original support is informative about stability
but cannot demonstrate recovery. Report wholly interior gains and
exterior costs separately. Compare with the independent whole-region
minimum if its per-region allocation is resolved. At a touching
endpoint check the target memberships in the independently enumerated
full hull as in the original study. Keep abstentions and failures.
TopoMT [#179](https://git.uibcdf.org/MolI/topomt/issues/179) owns the
chamber decision.
