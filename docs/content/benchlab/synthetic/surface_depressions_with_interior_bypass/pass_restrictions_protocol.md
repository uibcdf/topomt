# Test which passages control access between two depressions

Use the [original geometry and paths](protocol.md) and the
[displaced northern row](wall_sweep_protocol.md), with the same
0.9375 Å probe. The following lengths are in lattice units of 2.5 Å.
Keep the original lifted starts above $(\pm1,0)$ even when the
minima move. Ask separately about passage between these positions
and access from each to any part of the **original** hull.

## Predictions before the joint partition

Take $x=0$ as the divider. Use heights $c=73/64$ and $147/128$.
On the divider, below or at $c$, assign positive $y$ to the north
pass and negative $y$ to the south pass. The central atom excludes
$y=0$ there. The third crossing includes everything above $c$.
In addition to the two original low paths, use a path halfway to
the moved northern row at $y=5/8$, below the lower height. Retain
the original high bypass. Verify their entire segments.

| Floor | Height | Low passes | Side windows below or at the height | Full divider masks | Capped masks |
| --- | --- | --- | ---: | ---: | ---: |
| Symmetric | 73/64 | None | 0 | 2 | 1 |
| Moved row | 73/64 | North | 2 | 4 | 2 |
| Symmetric | 147/128 | North and south | 12 | 8 | 4 |
| Moved row | 147/128 | North and south | 12 | 8 | 4 |

A spacing $d$ between consecutive sites along the divider or a
side of the footprint leaves a free interval at the height exactly
when $c^2+(d/2)^2>(5/4)^2$. No other floor site is closer there.
The bottom is covered. The virtual ceiling is never an exit. Each
side window belongs to the original single hull opening. Verify
its midpoint against all atoms and its membership in the adjoining
lower half. At full height each start also has a direct roof exit.

## Test every subset

1. With the full hull, remove each subset of the available crossings
   **only on the divider**. Always allow climbing on each side.
2. Limit the entire domain to $z\le c$ and remove each subset of
   the available low passes. Preserve access to the actual side
   windows when present.

In each experiment predict a connection exactly when some admitted
crossing remains. Each surviving path is a positive certificate.
For disconnection require exhaustive coverage of the free divider.
Omitting a sampled path cannot supply a negative certificate.
Check both exits independently of passage. The two experiments with
the same allowed crossings can disagree on escape and volume.

## Independent and native checks

Use the finite power-cell validator for both full boxes and all
four capped boxes. Verify the fixed points, all twelve potential
side windows and each admitted route. Bound total and component
center volumes to absolute width $10^{-9}$ nm³. Reflection in $x$
halves the total in each layer. Compare with the four sectors of
the public joint partition, including the original opening on each.
Retain parallel portals between the same sectors. Check the two
original tied passes and the moved first pass, the horizontal layers,
the vertical section, route clearance and attribution on the captured
parent. Repeat with strict Python and Rust, SciPy/Qhull, shared faces,
positive-area dry adjacency, one worker and no size filter.

The selective masks are a BenchLab calculation from the reported
incidences. The public joint query blocks whole selected patches.
No additional mouth, child, junction or type change follows from a
virtual cut.
