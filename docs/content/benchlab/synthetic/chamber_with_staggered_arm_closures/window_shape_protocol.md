# Can the shape of a section identify a chamber window?

Opening a pair of opposite walls may leave an elongated slot
inside the chamber. A passage constrained in both transverse directions
could instead mark the start of an arm. Test this idea on the known
[ambiguous chamber](fixed_sections.md) and on matched changes to the
walls. Earlier results and construction labels are known. We reserve
two combinations of edits and a one-sided perturbation below before
measuring the shape. This study assumes the axes and candidate planes.

## Which changes should matter?

Use the open probe of radius 3/32 nm throughout. Start with the
[long east arm](../chamber_with_four_windows/index.md) and retain
the entire hull and atom IDs. Cross two independent changes, in nm.

* **Extend the chamber.** Set the two atom radii at $(1/4,0,\pm1/4)$
  to $1/16$, as in the shorter moved-neck control. The construction
  moves the east window from 1/4 to 1/2.
* **Tighten a distal throat.** Set the four cardinal radii around
  $x=3/4$ to $9/64$ as in the [serial case](../chamber_with_serial_necks/index.md).
  Leave the chamber window unchanged.

Include neither edit, each separately and both together. As a separate
challenge, start again with neither edit and increase only the radius
at $(1/4,-1/4,0)$ from $1/8$ to $17/128$. Keep the window at 1/4.
Check the chamber box, open paths and hull using the independent
reference and compare the full native graph and public result.
Check that the distal edit actually reduces free area at 3/4.

Retain these previous controls with their original window distances.

| Geometry | Arm and distance in nm |
| --- | --- |
| Staggered chamber, wide and tighter north interior | East 1/4, north 1/2 |
| [Four buried-site variants](branch_mesh.md) of the tighter case | Same two windows on each mesh |
| [Two internal necks](../chamber_with_two_internal_necks/index.md) | East 3/4 |
| [Displaced cardinal atoms](../chamber_with_laterally_offset_window/index.md) | East 1/4 |
| [Two displaced windows](../chamber_with_two_offset_windows/index.md) | East and west 1/4 |

## Fixed measurement and decision

Test all positive multiples of 1/4 nm strictly before the hull on each
named arm. At each station measure the area accessible to probe centers
in the transverse square of half-width 1/8 nm about the original axis.
Require one free patch clear of the square's edge. Cross-check the
area by integrating over the planar power diagram. Retain an unresolved
result if a required measurement is unavailable.

For uniform area on the patch take the two eigenvalues of its centered
covariance, $\lambda_1\geq\lambda_2$. Measure elongation by

$$
e=\frac{\lambda_1-\lambda_2}{\lambda_1+\lambda_2}.
$$

Bound the area and first and second moments by rational subdivision
to depth 12. Integrate wholly free rectangles exactly. Enclose partial
tiles using their full area and coordinate extrema, including zero.
A proven quarter-turn symmetry about an interior point gives $e=0$
exactly, even for a translated patch. Equal variances need not imply
a circular contour.

Retain every plane whose lower bound is at most the smallest upper
bound. Use a unique survivor. When all survivors have proven zero
elongation, report the tie and select the innermost **by convention**.
Leave other overlaps undecided. Record these decisions before comparing
with construction labels. Report strict distinctions, ties, abstentions
and errors separately. Require agreement through both edits, the
buried sites and asymmetric windows for transfer. A failure rules out
this selector as a general rule, even if some sections are informative.
Keep the [other admissible partitions](fixed_sections.md#how-much-does-the-reference-tell-us)
available regardless of the result.
