# An oblique participant-facing patch

Transform frame 1 of the [planar interface control](index.md) by
$(x,y,z)\mapsto(x-y,x+y,z)$. The retained chains lie on planes
normal to $(1,1,0)$. The supplied direction preserves orthogonality of
the tangential axes and stretches the original $y$ extent by $\sqrt{2}$.
The projected overlap thus has area $\sqrt{2}/8$ nm². Its square is
exactly $1/32$ nm⁴.

Project both captured footprints onto the midplane and intersect
their polygons. At a 15 Å probe, one expanded atom covers all
centers, independently certifying the fully dry center hull.
Six dry tetrahedra contribute positive-area slices to the overlap.
Their clipped sections have disjoint interiors and cover the patch
exactly. The receipt records participant source indices, each carrier
and its polygon. The same support is recovered from the saved capture
under a picometre unit policy. Reading it on another frame is rejected.

The [public registration](../../../user/reading_topography.md#supply-an-oblique-normal)
uses the same normal and verifies the same six dry carriers.
The gap squared is $9/32$ nm². A gap limit of $9/16$ nm admits
the patch and a limit of $1/2$ nm excludes it while preserving the
projected polygon. With the same transform on the other frames,
line, point and empty intersections keep distinct outcomes.

```bash
python -m devtools.benchlab.oblique_interface_patch /tmp/oblique_support.json.gz
```

Download the {download}`oblique patch receipt <oblique_support_v1.json.gz>`.
