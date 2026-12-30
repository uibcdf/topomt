# Infer a separating neck from the lateral trench

This BenchLab experiment follows the [known-neck comparison](lateral_recess_transverse_protocol.md)
under [#178](https://git.uibcdf.org/MolI/topomt/issues/178) and
[#179](https://git.uibcdf.org/MolI/topomt/issues/179). Keep the original
233-atom input, the straight course and the archived strict captures at
0.9375, 1.09375 and 1.25 Å. Leave the public registry intact.

## Generate candidates

Give the search the course endpoints, the atomic spheres and the captured
wet component containing the course. Reuse the maximum lateral excursion
from the side-arm study. Its perpendicular must be a hull normal. Keep
ties unresolved. The outermost witnesses in the chosen direction define
the distal targets for the cut. The independently verified neck plane,
approach to the recess and recess-centre position are held for evaluation.

Project the atomic centres onto the selected direction. Use the layers
strictly between the course and the farthest wet witness, and sample the
midpoints between successive layers and the endpoints of this interval.
If more than 16 sections are proposed, report an unresolved search. For
each section, evaluate each connected free patch in the course parent
as a separate candidate. Use exact sectional area intervals. A patch
needs a free witness inside the finite hull and positive lower area.

## Check the complete parent

Virtually block one patch at a time on a shared exact arrangement of
the proposed planes. Restore every other crossing for each trial. The
complete parent, including paths above the candidate, participates in
every test. Require precisely two surviving pieces. The first contains
the course and all its original openings. The second contains the
outlying witnesses and has zero physical openings. Every blocked portal
must join those two pieces. Keep rejected choices and their reasons.
Rank the qualified choices by area, reporting every overlapping minimum
interval and retaining ambiguity. This orders the sampled choices only.

Compare the winning geometry with the independently verified neck,
distal witness, area and volume. Check the clear course prism, the whole
volume and the original mouth. The two open probes should leave one
mouthless region with a feasible centre. At exact contact the distal
witness already belongs to a registered void and the original neck
should supply no positive opening in the course parent. An unsupported
result or geometric difference is an observation to retain.

## Reject a bypass

Reuse the symmetric [two-depression control](../../docs/content/benchlab/synthetic/surface_depressions_with_interior_bypass/pass_restrictions.md)
at 0.9375 Å. Insert its stored horizontal plane at the higher cap to
distinguish the two low passes from the upper crossing. Recompute the
complete arrangement including both sides of that plane. Block the low
passes individually and together while permitting vertical crossings
through the horizontal plane. Require that the parent remain connected
and verify the pre-existing all-atom upper path. Also block all crossings
of the vertical divider for comparison. Both resulting pieces should
still touch the original mouth, so this divider fails the pocket-extent
test too. The horizontal plane is an analysis boundary with no new mouth.

Run Python strict clipping with SciPy/Qhull and one numerical worker.
Record the candidate list, area, topology and independent check for each
trial. Preserve the native wet and dry evidence and public records.
