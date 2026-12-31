# Infer a recess neck with no parallel hull face

This control under [#178](https://git.uibcdf.org/MolI/topomt/issues/178)
and [#38](https://git.uibcdf.org/MolI/topomt/issues/38) extends the
[bent and oblique transfer](trench_irregular_transfer_protocol.md).
Hold the reference neck and all reference witness positions out of
candidate generation. Preserve the captured public registry.

## Move the outer hull independently of the neck

Start with the original 233-atom lateral recess. Move only the two
outer rows of walls at the minimum and maximum y coordinates. For a
site on either of those walls map its y coordinate to $y+z/256$.
Keep all interior sites, including the neck, fixed. Then apply the
exact 3–4–5 map used in the earlier oblique test and scale all radii
by $5/4$. The full center hull is the image of the original box with
its y faces tilted. Verify its eight corners from all received sites.
Its top and bottom planes and x walls cannot be parallel to the
transformed neck, and both tilted y walls have a nonzero z component.
All received values remain exactly representable in binary64.

## Compare the two sources of candidate directions

Find the original open parent and the higher-probe enclosed descendant
with the earlier exact inclusion procedure. Sample 1.171875, 1.3671875
and 1.5625 Å on the same mesh. Keep the open and enclosed witnesses
from the first partial enclosure.

First run the hull-normal proposal rule from the earlier study.
Separately enumerate unique Delaunay face triples from the received
mesh. Keep the planes whose normals are tangent to the original
mouth face. Orient them toward the enclosed witnesses and require
the plane to lie strictly between all open and enclosed witnesses
in that projection. Deduplicate exact plane equations and retain the
number of mesh triangles supplying each equation. Score each source
of proposals using the same checks. If either gives more than 16
distinct eligible planes, retain a budget result. Do not rank tied
passing cuts.

Validate a proposed plane with the complete all-atom section at both
radii. Require one positive connected free patch at the base radius
and none at the larger radius. At base radius the selected patch must
separate a connected mouthless piece from the connected approach
that retains the original opening. Report the base distal and
higher-probe enclosed center volumes.

## Independent reference in the original frame

Both altered outer walls remain farther than one expanded radius
from the neck at every sampled radius. The original exact neck
closure carries over. Check the original base approach, the distal
point at closure and the vertical escape from the exterior course
against every modified sphere in the transformed input.

Write $s=1/256$, $H=0.25$ nm and $D=3Hs$. In the unscaled
construction every original outer wall beyond the neck has a complete
grid. Picking the nearest z layer incurs at most $H/2$ vertically.
Its shear moves the boundary in y by at most $sH/2$. Consecutive rows
within that layer are at most $H+D$ apart along y. This gives the
conservative squared covering distance $(H/2)^2+((H+D+sH)/2)^2$ on
these outer faces, including the tilted back wall. At contact it is
below the squared expanded radius. Together with the blocked neck
this certifies a genuinely enclosed distal witness.

Bound the distal volume at the base and closing probes using the
frozen lateral intervals. Widen each interval in either direction
by the volume between the old and new distal hull walls plus
$4R^2\sum_i|\Delta_i|$ for the modified distal wall spheres, where
$R$ is their expanded radius in the original frame. The second bound
follows from the one-sided loss of at most $|\Delta_i|$ along lines
parallel to each shift. Scale the resulting volume by $(5/4)^3$.
Compare the exact transformed neck, the sampled enclosure and the
public volume intervals with this reference after proposal selection.
