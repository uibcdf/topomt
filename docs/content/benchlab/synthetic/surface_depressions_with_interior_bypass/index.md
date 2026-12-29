# Two surface depressions and an interior bypass

Two dimples in the same molecular wall can communicate along that wall or
through the space above it. Can the DFN tell those routes apart? This
synthetic surface gives the probe two equivalent low passes and a shorter
interior route between the same basin centers.

## Where the passes should be

Start with a floor of spherical atoms spaced 2.5 Å apart. Remove two
separated atoms from the middle row. The two gaps form depressions in the
wall that bounds the center of a 0.9375 Å probe. Four small sites above
the floor complete the center hull. They lie away from all three routes.

The floor atoms have equal radii, so the wall height at a horizontal
position follows from the distance to the nearest floor site. At each
basin center the wall is 1.875 Å high. Any route from one basin to the
other must cross the plane midway between them. The wall is lowest at
two points on that plane, at $y=\pm1.25$ Å and height 2.86411 Å. Either
point provides a continuous pass along the wall.

We measure the free part of the middle section below two virtual height
caps, then repeat with the full hull. A cap limits the space available
to the center for this measurement.

| Upper limit (Å) | Free apertures in the middle section | What the probe can do |
| ---: | ---: | --- |
| 2.85156 | 0 | The section blocks every connection below this height. |
| 2.87109 | 2 | A route is available through each wall pass. |
| 7.5 | 1 | The passes open into the same space as the interior bypass. |

At the higher virtual cap, each aperture covers around 0.00011233 Å².
That area describes this section at the stated cap. The full center hull
contains one finite region and one exterior opening, as verified by the
independent power-cell reference.

## What the graph can tell us

DFND traces all three paths in the same finite wet component. Each
of the three checked paths takes five region crossings. The graph
returns a minimum-hop route that follows the northern pass on this
mesh. The bottom-up tree puts both starting regions at depth one
and first joins them at depth zero. Its joining plateau includes
the northern and southern passes as well as the interior bypass.

The coordinates distinguish the paths. The two verified near-wall
paths are each 8.39741 Å long. Every path under the higher cap is at
least 5.91308 Å long. The bypass is 5.82270 Å long and crosses the
middle plane over the central atom, clear of both low apertures.
DFND also finds positive wall area on the two source atoms that meet
at each pass. That evidence connects the two low apertures to the
declared wall. Hop depth supplies the join on this mesh. The section
and wall evidence locate the passes in space.

What happens if one pass closes? The [selective closure study](pass_restrictions.md)
shows how to keep the parallel routes distinct and check whether
each depression can still reach the exterior.

Both DFND clipping backends agree on the SciPy/Qhull mesh. The case
checks known landmarks and supports automatic detector development.
The [follow-up with a moved row](wall_sweep.md) locates the deepest
basins and the first wall passes without supplying those landmarks.
The [separated wall banks](interior_only.md) keep an interior
connection when every wall path between the depressions is gone.
The [raised-wall control](raised_wall.md) locates a true wall pass
when one of the supporting atoms lies above the others.
The [overhang control](overhang.md) follows a passage that opens,
closes and reopens as a horizontal cut rises.
The [displaced separator](displaced_separator.md) infers the plane
position from the captured walls and route crossings.
The [oblique separator](oblique_separator.md) infers the orientation
and position of a tilted vertical wall from its DFND support.
The [paired overhangs](paired_overhang.md) test whether the search
retains two equally supported separators along one connected passage.
The [staggered overhangs](staggered_overhang.md) separate the local
openings from end-to-end passage in a horizontal section.
The [inclined overhangs](inclined_overhang.md) compare gaps along
a moving line with passage through the full horizontal section.
The [mixed separators](spatial_separator.md) test joint inference
of direction, lean and position from wall atom triples.
The [changing footprint](switching_footprint.md) follows a separator
as one end of the horizontal cut moves to a different hull face.

## Read the result from Topography

Use [the surface-pass query](../../../user/reading_topography.md#does-the-saddle-lie-on-a-continuous-wall)
on the registered parent, supplying the source atom indices of the floor.
The symmetric floor returns both first passes. Moving the northern row
leaves a single earlier pass at 2.70633 Å. The detached floor gives a
five-crossing interior route and certifies that the two wall layers are
separate at 0.5 Å thickness. At 0.625 Å the closed-ball bound permits a
tangent contact, so the wall-layer result is unresolved. The interior
route remains present in both cases.

Use [the layer passage query](../../../user/reading_topography.md#can-the-probe-pass-through-a-cut-in-a-noncoplanar-wall)
on the raised wall, inclined walls or paired columns. At 3.0078 Å in the
gentler inclined wall, the two basins separate in the section and connect
inside the capped volume. The staggered columns have west–center and
center–east passages at different levels. The three basins all connect
in the cap up to 3.046875 Å. Each supplied separator keeps its own free
gaps and their basin incidence.

The [wall-event query](../../../user/reading_topography.md#where-does-a-gap-open-or-close-on-a-wall)
recovers the exact height and position bounds of the two raised-wall
openings at 2.94852 Å and 3.07451 Å. The inclined control also recovers
the northern reclosure at 2.98491 Å and reopening at 3.04200 Å. Use the
adjacent samples to inspect which basin points connect around each event.

The [wall inference query](../../../user/reading_topography.md#find-the-wall-from-two-basin-tracks)
finds the raised, tilted and oblique walls from the registered parent
and the prescribed basin tracks. Its raised-wall result reports a
motif at the first joining gap. The symmetric control retains two
tied motifs. The paired columns and detached banks keep both verified
sectional planes with their separate evidence.

{download}`Atomic input and settings <input_v1.json>` ·
{download}`Independent reference <reference_v1.json.gz>` ·
{download}`Native observations <observations_v1.json.gz>` ·
{download}`Registered parent results <public_surface_passes_v1.json.gz>` ·
[Study protocol](protocol.md).

The [boundary alternatives study](../branched_tube_y/boundary_alternatives.md#different-wall-routes-can-cross-one-planar-patch)
tests how the two wall paths and the upper bypass are assigned on the full-height plane.

```{toctree}
:hidden:

protocol
pass_restrictions
wall_sweep
interior_only
raised_wall
overhang
displaced_separator
oblique_separator
paired_overhang
staggered_overhang
inclined_overhang
spatial_separator
switching_footprint
```
