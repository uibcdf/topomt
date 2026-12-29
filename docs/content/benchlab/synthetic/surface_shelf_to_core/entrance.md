# Can a section separate two parts that both have a way out?

**Yes.** Picture a probe on the shelf and another at the bottom of
the depression. Seal the entire free section between them. They
can no longer meet inside the hull. Each can still move straight up
to the **same exterior opening**. A route through the ocean would
leave the region we are studying.

The distinction matters when looking for a pocket behind a groove.
Even the flat control, where an atom fills the depression, has a
separating section.

## Which paths did we interrupt?

The [two stations](entrance_protocol.md) on the north and south
approaches lie in the interior. At both probe radii, 0.9375 and
0.78125 Å, DFND places them in **one connected portal** in the
specified plane. Here is what happens as we change the restriction.

| Restriction | Can the probe cross inside the hull? | Evidence |
| --- | --- | --- |
| Stay within 0.5 Å of a wall until entry | Yes on the attached shelf. No on the detached shelf. | [Two verified approaches and a bound across the gap](index.md) |
| Block passage through the plane up to a height of 3.125 Å | Yes in all three geometries if the probe can leave the wall layer. | Rise on the left, cross at 3.75 Å and descend on the right. |
| Block the entire free portal | No in any of the three geometries. | Two separate parts remain. A vertical path from each reaches the original opening at 7.5 Å. |

In the flat control, the old target overlaps an expanded atom. We
use a raised point above the filled site for the last two tests.
Its accessibility says nothing about a surviving depression.

The geometry explains the result. The expanded floor atoms reach
no higher than 3.125 Å and the roof atoms reach no lower than
6.25 Å. A free center can move vertically to the clear plane at
3.75 Å while keeping its horizontal position. This connects the
free section and each side separately. Any path between sides must
cross the section. Blocking just the low band leaves a crossing above
it. The full portal blocks that crossing as well.

## What does Topography report?

For each original geometry and radius, DFND registers one `Pocket`
(`POC-1`) and one `Mouth` (`MOU-1`). Here `Pocket` records the
one-opening access family of the whole region. The flat case shows
why this label alone cannot establish the shape of a local recess.

* `get_probe_access_profile` puts the two stations inside the hull
  and both vertical endpoints on the boundary.
* `get_feature_section_partition` returns `separating` at either
  station. Both remaining parts retain opening 1. A witness on the
  plane is valid for a closed half-space. The two vertical paths
  independently verify points strictly on opposite sides.
* `get_feature_route_clearance` confirms the high crossing and the
  two exits. We checked all segments against every atom. Only the
  last point of each exit belongs to an opening.

These are tests of supplied paths and sections. Choosing an entrance
automatically or deciding whether the entire finding is a groove or
a pocket requires additional shape and extent evidence.

## Reproduce and inspect the evidence

The finite validator recovered the original single region and hull
patch in all six cases. Strict Python and Rust agreed on both graphs
and the public observations within each dry adjacency policy.
We checked the component and opening keys against each capture
before comparing their support across `face` and `positive_area`.
These controls contain no full-dimensional dry cells. The comparison
does not test a change in dry connectivity.

Use the development checkout, a fresh output directory `$out` and
the strict release library `$dfn_clip`. Each run uses SciPy/Qhull,
shared faces, one worker and a zero size filter.

```bash
for name in attached detached flat; do
    python -m devtools.benchlab.shelf_entrance "$name" "$out/$name-entrance.json.gz" --rust-library "$dfn_clip"
done
```

* {download}`Attached shelf <attached_entrance_v1.json.gz>`
* {download}`Detached shelf <detached_entrance_v1.json.gz>`
* {download}`Filled depression <flat_entrance_v1.json.gz>`

```{toctree}
:hidden:

entrance_protocol
```
