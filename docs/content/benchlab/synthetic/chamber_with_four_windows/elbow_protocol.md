# Does including an undecided region admit part of an arm?

On the [straight controls](neck_controls.md), both regions with equal
votes for chamber and arm lay wholly inside the chamber. We will test the
same two predictions on a junction with a right-angled arm. The outcome of
interest is an equal vote whose accessible volume extends outside the four
registered windows. Finding one would give a physical cost to automatic
inclusion. Finding none leaves that question open.
{download}`Registered coordinates and radii <elbow_input_v1.json>`

## Fix two positions for one bend

Use the same rectangular lattice, central caps, three straight arms and
central window planes in both structures. From the center the fourth arm
travels east, turns north at either 5 or 7.5 Å, then reaches the north face
after another 5 Å. The original north arm also ends on that face. The two
outlets must occupy different permeable patches. Both models put the west
outlet at −10 Å. Number atom sites before introducing vacancies. Score
each structure in its own tessellation.

At 0.9375 Å expect one connected interior with four exterior mouths.
Check an uninterrupted path along each arm, including both legs of the
bend. Define the physical chamber by the free space between the four
window planes, 2.5 Å from the origin. Also check the central clipped box
for one interior with four windows. At 1.25 and 1.328125 Å test sealing at
these windows, and compare the enclosed central component identities and
full-hull inventory to DFND. At every radius record the independent outcome
even if the expected geometry fails a check.

## Freeze the graph prediction first

Use the [registered straight-arm calibration](neck_controls_protocol.md)
without adding exemplars. For each new open DFN, find the central
footprint by following the sealed components across the probe schedule.
Compare distance to the footprint with distance to the competing sealed
regions and mouths. Only regions tied at this first step receive a vote
from their four mouth distances. The primary comparison uses the four
offsets from the footprint, sorted across mouths. A second tie occurs
when this profile is equally close to the central and arm exemplars.
One policy excludes these undecided regions and the other includes them.
Keep the raw-distance votes and strict hop support for comparison.
Freeze the selected IDs, votes and model identities from both native
backends before evaluating geometry. Withhold a prediction if the graph
cannot identify the required junction or central remnant.

## Measure what the two policies change

Use the independent all-atom checker on the full hull and on the central
box. Check all four named terminal points, including the two on the same
face. At the open cut integrate the accessible volume of each predicted
support inside and outside the box. Record captured, missed and excess
volume. For **each original hop tie** report its profile vote and its two
physical volumes. This distinguishes an exterior region correctly rejected
by its profile from an exterior region on which the profile is undecided.
Keep mixed regions and unresolved intervals visible. A positive lower
bound proves nonzero volume and a zero upper bound proves absence.
Withhold the individual score when only part of a multiply occupied
tetrahedron is selected and a separate integral is unavailable.

Report both bend positions, including cases with no first or second ties.
Keep the original two policies and these two inputs fixed for this test.
The public chamber designation remains under [TopoMT #179](https://git.uibcdf.org/MolI/topomt/issues/179).
