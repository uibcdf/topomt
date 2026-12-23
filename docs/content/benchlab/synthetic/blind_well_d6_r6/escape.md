# Three pockets, three outcomes

Put a 1.4 Å probe at the center of the [opened shell](../shell_with_opening/index.md),
on the axis of the [shallow well](index.md) or in the middle of the
[surface groove](../surface_groove/index.md). In all three systems DFND
with `shared_faces` reports one `Pocket` with one `Mouth`. From each of
these positions, one of the six Cartesian rays reaches the exterior and
the other five hit atoms. **Which probe can become trapped as it grows?**

Only the one in the shell. Follow a fixed **probe center** and ask two
questions. How large a probe can fit here? How large a probe can still
escape from here along its best route? A gap between these limits gives
a range of radii at which the probe fits but cannot get out.

| Probe center | Escape limit (Å) | Fit limit (Å) | What happens as the probe grows? |
| --- | ---: | ---: | --- |
| Shell origin | 2.00974–2.01475 | 4.16806 | The opening closes. At 3 Å this same point is in a `Void`. |
| Well axis, 6.4 Å above the base | 1.68272 | 1.68272 | This point becomes inaccessible because the probe overlaps an atom. |
| Well interior A | 2.33769 | 2.33769 | At 2.2 Å it reaches the second mouth. |
| Well interior B | 2.22767 | 2.22767 | At 2.2 Å it reaches the first mouth. |
| Groove midpoint, height 5.5 Å | 2.94183 | 2.94183 | At 2.2 Å the probe can still leave straight up. |

Values are rounded. Both limits are suprema and contact excludes a probe.
The measurements use the independent reference models. The
[notebook](inspect_escape.ipynb) plots the intervals, follows the public
parents and shows which wall or mouth each ray reaches.

## A split can leave both sides open

At 1.4 Å the two interior well points belong to `POC-1` and reach `MOU-1`.
At 2.2 Å the first point belongs to `POC-2` and reaches `MOU-2`, while the
second belongs to `POC-1` and reaches `MOU-1`. These IDs are local to each
result. The same spatial positions establish the correspondence.

The original reference points for the two regions at 2.2 Å lie exactly
on the hull. They identify the openings, but an outward ray there can
have zero length. In a follow-up to the [frozen protocol](escape_protocol.md)
we moved each point downwards by half the lower bound on its distance to
the first wall. A and B now lie 0.16174 and 0.03080 Å inside along these
lines. Each segment remains free at both radii. The test follows the two
boundary points and the two interior points separately.

Both new parents have a maximum depth of four interior crossings.
The groove has the same maximum. Depth, a single direct exit and the
number of registered mouths leave the shape of the depression open.

The [volume and opening study](../surface_groove/open_volume_ancestry.md)
follows the original well Pocket through an additional 1.8 Å cut.
It verifies the two openings at 2.2 Å against their common physical
ancestor on the hull.

## What about radii between the observations?

For the well and the groove we can answer a stronger question. **At every
radius from the received 1.4 Å upwards, every fitting center anywhere in
the atomic-center hull can reach its boundary.** At a radius with no free
center there is nothing to track. The proof permits curved paths. The
[vertical path proof](../local_exits_and_walls.md) gives the more specific
direction of escape over the central prism of the groove.

For either lattice let $R$ be the common atomic radius, $a_i$ the atom
centers and $c(x)=\min_i\|x-a_i\|-R$ the clearance. For probe radius $r$,
the center is free where $c(x)>r$ in the closed hull. Suppose a free
component has no route to the hull boundary. Its closure is compact,
so clearance attains a maximum there. The maximum exceeds $r$. A free
point of the closure belongs to the same component since a sufficiently
small ball around it, intersected with the hull, is free and convex.
The maximum must therefore be in the hull interior. It is a **local
maximum of clearance**.

To rule this out we cover the bounding box of all centers, including
the entire hull. In each closed box we compute the smallest and largest
squared distances to each candidate site. The smallest of the upper
bounds bounds the nearest squared distance everywhere in that box.
Every site whose lower bound exceeds it can be discarded. We keep ties.
Three checks then suffice for these two systems.

- **Covered.** The upper bound is at most $(R+r_0)^2$ for the lower probe
  $r_0$. No larger probe fits anywhere in the box.
- **Fewer than four candidate sites.** The nearest centers cannot surround
  a point in all three dimensions. A normal to their affine span, with
  a suitable sign, increases their distances for a sufficiently small step.
- **A separating direction.** Find a vector $d$ such that
  $(x-a_i)\cdot d\ge 0$ for all points in the box and every candidate.
  Moving a small positive distance along $d$ increases all their squared
  distances, even at equality, because the quadratic term is positive.
  All other sites have a strict distance gap at the starting point.

For the last two checks the step can stay inside the hull at any interior
point. Remaining boxes split into eight. Bounds and projections use exact
integers after scaling the received numbers. The first scan using only
axes and diagonals left 32 unresolved groove boxes near the ends. Adding
2:1 slopes in every coordinate plane allowed an oblique step away from
both a floor and an end wall. The table uses that same set of directions
on every system. Counts include internal boxes in the first column only.

| Model | Boxes visited | Covered leaves | Fewer than four | Separated | Unresolved leaves |
| --- | ---: | ---: | ---: | ---: | ---: |
| Shallow well | 5,961 | 4,914 | 136 | 166 | 0 |
| Groove | 6,321 | 4,553 | 208 | 770 | 0 |
| Opened shell, control | 3,945 | 744 | 1,039 | 1,649 | 20 |

The 20 unresolved boxes alone tell us nothing about confinement. In the
shell a [verified path and full boundary cover](../origin_access_brackets.md)
independently bracket escape. The origin remains free past closure.
As long as the atom positions and radii stay fixed, increasing the probe
cannot reopen a blocked route.

## Scope and replay

These results apply to the stored geometries with uniform radii and
the stated lower probe. They give no prediction for smaller probes or
unequal atomic radii. A straight tube can also let every fitting probe
escape. To distinguish a groove from a well or a tube we still need
spatial extent, wall shape and the distribution of exits along the feature.

Download the {download}`notebook <inspect_escape.ipynb>` and
{download}`observations <escape_v1.json.gz>` into one directory.
The archive preserves the model identities, bounds in nm, ray contacts
and parent, mouth and region IDs. The shell uses the local 66-atom
reference for distances. The molecular reader uses the original parent
indices and a carbon radius one binary64 step larger. We checked both
models at the stated endpoints. The well and groove models match exactly.

From a checkout, `python -m pytest tests/test_escape_cover.py tests/test_single_opening.py`
checks the bounds and replays the observations against the saved data on
each available strict backend. The continuous proof is independent of
DFND. Python and Rust reproduce the endpoint observations. The public
`Pocket` label here describes one opening under the strict policy.
[How DFND assigns a family](../../../dfnd/classification.md)

```{toctree}
:hidden:

escape_protocol
inspect_escape
```
