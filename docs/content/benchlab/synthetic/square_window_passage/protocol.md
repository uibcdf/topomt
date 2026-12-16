# Extending a square entrance

Can the length of an enclosed passage change while its end apertures and
its exterior connectivity remain unchanged? Keep the grid spacing and
probe of the [regular lattice](../pathological_perfect_cube/index.md).
Isolate one square in a straight prism. These overlapping spheres form a
geometric control. They have no force field or assigned chemical structure.

## Fixed measurements before the native query

Use the {download}`coordinate table <input_v1.json>` with no randomization.
Interpret decimal values as binary64 nm, then use their exact rational
values. Layer $j$ contains source IDs $4j$ through $4j+3$ at $z=jb$,
with $b=1.875$ Å. Keep the original IDs on every subset. The four
transverse positions are $(\pm a,\pm a)$, $a=1.75$ Å. Use an atomic
radius of 1.88 Å and a probe radius of 0.4 Å. The expanded radius $R$
is their sum. Allow a center on the convex hull and exclude contact
with every expanded ball.

Keep layers 0 and 8. Insert layers 1 through $k$ in order, for
$k=0,\ldots,7$. The hull remains 3.5 by 3.5 by 15 Å, and the nearest
layer on each end face stays fixed. Compare $k=4$ separately with the
central gap, which moves two layers to the far end. The multisets of
interlayer spacings are identical in that pair.

## Predictions

Let $d(z)$ be the distance to the nearest layer. The squared distance
to the nearest atom at $(x,y,z)$ in the hull is

$$
(a-|x|)^2+(a-|y|)^2+d(z)^2.
$$

Moving toward the axis within a section can only increase that distance.
Since $2a^2>R^2$, the axis stays free, every free point can reach it
and the two end openings remain distinct. The perimeter at height $z$
has a free point exactly when $d(z)>h=\sqrt{R^2-a^2}$. A side midpoint
then gives a straight route from the axis to the exterior. Equality
blocks that route. Within a closed interval of blocked sections, a
curved path cannot leave through the sides either.

For a gap of length $g$, each side has at most one connected opening
in that gap. Move toward the side midpoint and the middle height of
the gap to see why. At a corner, passage requires $d(z)>R$. Therefore

- $g\le 2h$ blocks the perimeter throughout the gap.
- $2h<g\le 2R$ permits four separate side windows.
- $g>2R$ joins the four sides in one opening.

Expect **one connected interior** throughout, with three openings for
$k=0$ through 5 and the central gap, six for $k=6$ and two for $k=7$.
The initial enclosed length should grow by $b$ per added layer until
the wall becomes continuous. The central gap preserves total enclosed
length and free volume by translation of the same set of gap profiles.
It changes the lengths attached to the two ends. Compare these lengths
and whether the midpoint allows sideways escape.

## Checks and limits

Bracket $h$ with rational endpoints less than $10^{-10}$ Å apart.
Check both sides of the predicted changes with all-atom segments.
Independently enumerate all regions and openings with the power-cell
validator. Locate the two ends and four side midpoints at the center
of the longest gap. Compare opening identities as well as counts.
For a tie among closed gaps use the first. Preserve a failed or
unresolved check before changing the model or the detector.

Run strict shared-face DFND with one worker, no size filtering and
the SciPy mesh. Check the native witnesses and hull patches against
the reference. Record the public parent, openings, mouth ownership
and mesh wall counts without assigning a preferred family in advance.
The analytic length describes this fixed prism. It supplies no general
threshold for classifying a channel in a molecule.
