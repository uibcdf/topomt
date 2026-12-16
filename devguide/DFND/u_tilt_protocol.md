# When does rotating a section change which mouth is reachable?

**16 December 2026 · [#180](https://git.uibcdf.org/MolI/topomt/issues/180).**
Fix this design before measuring the new planes with DFND. Use the
[side window U](u_sections.md) and its five-segment path at `57614c9`.
The two upper mouths are terminals for this path. The window on the right
is lateral. Keep this choice with the route. No catalogue change.

## Paired orientations

Use the same 100 sites, 1.4 Å probe, strict clearance, center hull
and received nm values. Use both arms at heights 5.5, 6, 7.5 and
9.5 Å as in the [original protocol](u_section_protocol.md). Add 5.1 Å
at each bevel start to test tilted cuts through the opposite upper
opening, and 11.9 Å to test positions near the upper mouths.

At each of these 12 stations compare the horizontal plane with the
two half-spans $L/16$ and $L/8$ of the [bend](bend_sections.md).
Clip the two ends of each secant to the path limits. Bound the arc
position error and use the same rounded secant normals as the bend.
Keep repeated planes. At 11.9 Å also try $L/3$ on both arms as a
separate stress test. This intentionally spans a distant turn even
near the end. Expect a plane reaching the near terminal here and
a plane meeting an inaccessible opposite terminal near a bevel.

## A continuous check on the left at 5.5 Å

In Å, write the plane as $z=5.5+m(x+4.5)$ and restrict $0\le m\le 1/4$.
Predict a bounded interval of access to the side window. The low
slope must clear the bottom lip near $(9,3)$ and the high slope must
pass under the central row near $(0,9)$. The 2D radii on $y=0$ are
$h=\sqrt{R^2-a^2}$ for the paired inner rows at $y=\pm a$, with
$R=3.28$ Å and $a=1.5$ Å. Test both inequalities

$$
2.5+13.5m>h\sqrt{1+m^2},\qquad
3.5-4.5m>h\sqrt{1+m^2}.
$$

Use the actual source values in the calculation. Verify that the
orthogonal feet lie on the segment throughout the range and exclude
all other rows from its swept rectangle. Compare the full profile
with $m=1/16$, $1/4$ and two cuts bracketing each transition within
$10^{-9}$ in slope. The horizontal control supplies $m=0$. Convert
the band to ideal secant half-spans where one endpoint lies on the
bevel and the other on the vertical arm. Keep the ideal family separate
from rounded estimates. Do not choose an orientation by its outcome.

## Independent checks

Each plane contains the $y$ direction. A free endpoint of the central
line at the hull proves presence. A free segment from the station proves
access. At an obstructed endpoint or at a blocking position on the
segment, certify that the entire line across $y$ is covered by expanded
spheres. Every in-plane path to that exit must cross that line. If a
barrier cannot be certified, stop this reference test. Do not generalize
a straight-segment test to arbitrary passages.

Record these predictions before native measurement. Compare the
complete in-plane partition and its assigned openings by direct
clipping and by slicing verified 3D power cells. Check each station,
all route crossings and perimeter witnesses. Bind every opening
to the registered parent and mouth, matching the original U study,
and repeat on the same SciPy mesh with both strict clipping backends.
Count distinct planes separately from station and orientation trials.
Report access to each terminal and to the side window separately.
A disagreement calls for review before any change to DFND. No
inference about continuous lengths or whole-channel morphology.

Use one low-priority CPU and bounded single-thread stages as in the
[earlier study](u_sections.md#reproduction). Start with the small
reference checks. Retain the inputs, decisions, uncertainty and
scientific attribution in the development record.
