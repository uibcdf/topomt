# Infer shape windows on the open trench course

This experiment under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
extends the [fixed-course transfer](fixed_course_extent_protocol.md).
The supplied windows and independent prisms are held out from the
window detector. Use the right-angle and tapered oblique 1.25 Å
captures and the existing `transition` control at 1.4 Å. The
transition has a separately certified depth and width with overlapping
bounds. Its expected result is an unresolved shape.

## Discover stable spans

From the captured mouth on the upper hull face, infer the longest
shortest course on the connected free inset section at half a probe
radius. Verify its segments against all atoms and verify the course
on the registered pocket. Measure depth and transverse width on
intervals of length at most one probe radius. Use secants with
one, two and four probe radii on each side. A span supports a shape
when all three windows report that shape by strict interval ordering
and every pair of their forward directions lies within the same
cone, checked by a positive dot product and squared cosine of at
least 4/5. Keep reasons for abstention. Group adjacent spans without
crossing gaps. To qualify a run require its lower projected length
to exceed the greatest upper width on that run.

For the initial volume replay consider one qualified cleft and one
qualified groove. A run needs a unique dominant Cartesian
longitudinal axis and a monotone coordinate along that axis.
Record the positions of the end cuts and three equally parameterized
interior stations at fractions 1/4, 1/2 and 3/4 along that coordinate.
Use the one-probe-radius secant of the run through each station.
Keep these physical stations unchanged under subdivision. Test the
original partition and the additional cuts at 7/8 along the cleft
and 1/8 along the groove. If two windows compete, retain the
overlap as uncertainty.

## Compare with withheld geometry

Before qualifying the volume reader, confirm that both bends
recover the middle half of each original clear reference box
along its longitudinal axis. Record the recovered fraction of
the full boxes as well. The small clear box spanning
$x\in[-31/16,-15/8]$ nm, $y\in[-15/64,15/64]$ nm and
$z\in[17/64,1]$ nm is independent evidence at the narrow end.
It must have zero attribution to the groove. Require no
qualified shape on the transition control. Preserve at least
one free turn witness as unassigned on each bend. Reject public
admission if any required extent or anchor fails. Record the
observed coverage and reason without adjusting the rule to
these three fixtures.

If the controls qualify, read the local observations, absolute
volumes and explicit remainder on the original pocket and
opening through the public partition and route queries. Preserve
the capture after save/readback, unit changes and rename.
