# Directions along a trench and connections below its windows

This diagnostic under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#179](https://git.uibcdf.org/MolI/topomt/issues/179) reuses the archived
[slotted trench](slotted_trench_controls.md), [bent sections](../../docs/content/benchlab/synthetic/curved_groove/recovered_bends.md)
and [open U](u_section_protocol.md). It runs on the captured courses and the
independent obstacle models.

## Width on a planar course

Keep the same spans and vertical depth bounds. Compare the direction of
each span with a secant taken over the route, centered at the span midpoint.
Use windows extending 1, 2 and 4 probe radii on each side, limited by the
course endpoints. Interpolate positions using upper rational length bounds.
Evaluate every scale. Give no width reading if the secant collapses, turns
back relative to the span, or crosses the obstacle model at section height.

Measure width at half depth along the normal to that secant in the opening
plane. Project the span onto the direction of the secant. Bound wall
distances from the projected strip and account for the sideways offset of
the original span. Require both contact bounds to lie beyond that offset.
Credit only forward projected length, so a fully sideways step contributes
zero. Require the original depth-width comparison and length criterion.

On the four trench models check the shallow interior, deep slit, exact
width-depth tie and unresolved end spans. For the shallow bent depression
use both archived sections half a probe radius below the opening. Compare
the direction changes along the genuine bend at all three scales. The
folded corner record is an applicability control for the planar method.
A recovered run supports a local description. Its length and the treatment
of unsampled space still matter for assigning a whole feature.

## Connections below a common face

At 1.25 Å the six named windows of the slot all have the same upper hull
plane. Check all 15 pairs with the all-atom segment predicate. Use the
original vertical lines, with a single horizontal segment joining each pair
at depth one eighth of the lattice spacing. The same test at the roof
provides blocked paths at contacts between adjacent windows.

In the open U, both mouths also lie on the upper hull plane. Use the
independent first-connection interval for these two mouths, with the
vertical distance measured from that plane. A verified path establishes an
upper bound on the depth needed to connect. Only a complete separating cut
or equivalent connectivity evidence establishes a lower bound. Treat
coplanarity, the presence of more than one window and the depth needed to
connect as separate observations. The test gives no universal threshold
for mapping those observations to a family.
